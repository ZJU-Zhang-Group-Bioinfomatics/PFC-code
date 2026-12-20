# Figure S10. Transcription-factor activity, ligand-receptor interactions and associations with clinical measures in SST neurons.
#
# Inputs : data/FigS10/  (result tables of the analysis steps in analysis/)
# Outputs: output/FigS10/  (PNG and PDF of each panel, plus the plotted values as CSV)
# Run    : from the package root,  Rscript --vanilla FigS10.R

set.seed(20261206)

# work from the package root whatever the calling directory
invisible(local({
  f <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  setwd(if (length(f)) dirname(normalizePath(sub("^--file=", "", f[1]), winslash = "/")) else getwd())
}))

## Panel A: transcription-factor activity differences (volcano plot)
local({
  set.seed(20261206)
  FS <- 1.30      # text enlargement
  RES_PNG <- 500

    geom_file <- "data/FigS10/panelA_plot_coordinates.Rds"
    out_png <- "output/FigS10/panels/panelA_TF_volcano.png"
    out_pdf <- "output/FigS10/panels/panelA_TF_volcano.pdf"
  dir.create(dirname(out_png), recursive = TRUE, showWarnings = FALSE)
  # page geometry: drawings = fill / stroke primitives (a circle drawing is [tag, x, y, r, ...]);
  # spans[[j]] = list(text, x0, y0, x1, y1, size, font, color, dir)

  g <- readRDS(geom_file)
  W <- as.numeric(g$page_pt[[3]])           # pt
  H <- as.numeric(g$page_pt[[4]])           # pt

  drawings <- lapply(seq_len(nrow(g$drawings)), function(i) {
    dr <- g$drawings
    d <- list(type = dr$type[[i]],
              kinds = as.character(unlist(dr$kinds[[i]])),
              rect = as.numeric(dr$rect[[i]]))
    d$fill <- if (is.na(dr$fill[[i]])) NULL else as.character(dr$fill[[i]])
    d$stroke <- if (is.na(dr$stroke[[i]])) NULL else as.character(dr$stroke[[i]])
    d$width <- if (is.na(dr$width[[i]])) NULL else as.numeric(dr$width[[i]])
    pv <- dr$prim[[i]]
    d$prim <- if (is.null(pv)) NULL else
      if (!is.null(dim(pv)))   # circle drawings: one row per circle = [tag, x, y, r, ...]
        lapply(seq_len(nrow(pv)), function(j) list(pv[j, 1], as.numeric(pv[j, 2:5])))
      else
        lapply(pv, function(pp) list(pp[[1]], as.numeric(unlist(pp[[2]]))))
    sv <- dr$segs[[i]]
    d$segs <- if (is.null(sv)) NULL else
      if (!is.null(dim(sv)))
        lapply(seq_len(nrow(sv)), function(j) as.numeric(sv[j, ]))
      else list(as.numeric(sv))
    d
  })
  spans <- lapply(seq_len(nrow(g$spans)), function(i) {
    sp <- g$spans
    list(text = sp$text[[i]],
         x0 = as.numeric(sp$x0[[i]]), y0 = as.numeric(sp$y0[[i]]),
         x1 = as.numeric(sp$x1[[i]]), y1 = as.numeric(sp$y1[[i]]),
         size = as.numeric(sp$size[[i]]),
         font = sp$font[[i]], color = sp$color[[i]],
         dir = as.numeric(sp$dir[[i]]))
  })

  kind_all_c <- vapply(drawings, function(d) {
    k <- unlist(d$kinds); length(k) > 0 && all(k == "c")
  }, logical(1))

  hw <- if (isTRUE(capabilities()[["cairo"]])) "cairo" else "windows"

  draw_panel <- function() {
    par(mar = rep(0, 4), oma = rep(0, 4), xaxs = "i", yaxs = "i")
    plot.new()
    par(usr = c(0, W, 0, H))
    par(family = "Arial")
    n_draw <- 0L
    for (idx in seq_along(drawings)) {
      d <- drawings[[idx]]
      rt <- as.numeric(unlist(d$rect))
      bx0 <- rt[[1]]; bx1 <- rt[[3]]
      brb <- H - rt[[4]]; brt <- H - rt[[2]]   # bottom / top in R user coords
      typ <- d$type
      allc <- kind_all_c[[idx]]
      if (allc) {
        cx <- (bx0 + bx1) / 2; cy <- (brb + brt) / 2
        r <- (bx1 - bx0) / 2
        if (identical(typ, "f")) {
          fill <- d$fill
          symbols(cx, cy, circles = r, bg = fill, fg = NA, add = TRUE,
                  inches = FALSE, xpd = NA)
        } else if (identical(typ, "s")) {
          stroke <- d$stroke; lw <- as.numeric(d$width)
          symbols(cx, cy, circles = r, bg = NA, fg = stroke, lwd = lw,
                  add = TRUE, inches = FALSE, xpd = NA)
        }
      } else if (identical(typ, "f") || identical(typ, "fs")) {
        prims <- d$prim
        for (p in prims) {
          tag <- p[[1]]
          if (identical(tag, "re")) {
            rc <- as.numeric(unlist(p[[2]]))
            rect(rc[[1]], H - rc[[4]], rc[[3]], H - rc[[2]],
                 col = d$fill,
                 border = if (!is.null(d$stroke)) d$stroke else NA,
                 lwd = if (!is.null(d$width)) as.numeric(d$width) else 1,
                 xpd = NA)
          } else {
            stop("unexpected prim in fill drawing: ", tag)
          }
        }
      } else if (identical(typ, "s")) {
        segs <- d$segs
        for (sg in segs) {
          v <- as.numeric(unlist(sg))
          segments(v[[1]], H - v[[2]], v[[3]], H - v[[4]],
                   col = d$stroke, lwd = as.numeric(d$width),
                   lty = 1, xpd = NA)
        }
      }
      n_draw <- n_draw + 1L
    }
    n_txt <- 0L
    for (s in spans) {
      cx <- (as.numeric(s$x0) + as.numeric(s$x1)) / 2
      cy <- H - (as.numeric(s$y0) + as.numeric(s$y1)) / 2
      bold <- grepl("Bold", s$font, fixed = TRUE)
      dirv <- as.numeric(unlist(s$dir))
      bw <- as.numeric(s$x1) - as.numeric(s$x0)
      bh <- as.numeric(s$y1) - as.numeric(s$y0)
      rot <- 0
      if (isTRUE(all.equal(dirv, c(0, 1)))) rot <- 90
      else if (isTRUE(all.equal(dirv, c(0, -1)))) rot <- 270
      else if (isTRUE(all.equal(dirv, c(-1, 0)))) rot <- 180
      # (tall narrow span on the left margin = the rotated axis title)
      if (rot == 0 && bh > 2 * bw && bh > 20) rot <- 90
      fsl <- FS
      if (cx > 0.72 * W) fsl <- 1.0
      par(ps = as.numeric(s$size) * fsl)
      # anti-clip guard: keep enlarged spans inside the canvas
      tw_in <- strwidth(s$text, units = "in")
      if (rot == 0 || rot == 180) {
        half <- tw_in * 72 / 2
        if (cx - half < 1.5) cx <- 1.5 + half
        if (cx + half > W - 1.5) cx <- W - 1.5 - half
      } else {
        half <- tw_in * 72 / 2
        if (cy - half < 1.5) cy <- 1.5 + half
        if (cy + half > H - 1.5) cy <- H - 1.5 - half
      }
      text(cx, cy, s$text, adj = c(0.5, 0.5), srt = rot,
           font = if (bold) 2L else 1L,
           col = s$color, xpd = NA)
      n_txt <- n_txt + 1L
    }
    invisible(list(shapes = n_draw, spans = n_txt))
  }

  render_to <- function(dev_open) {
    dev_open()
    on.exit(dev.off(), add = TRUE)
    draw_panel()
  }

  png_open <- function() {
    png(out_png, width = W / 72, height = H / 72, units = "in", res = RES_PNG,
        type = hw, antialias = "subpixel", family = "Arial", bg = "white")
  }
  pdf_open <- function() {
    cairo_pdf(out_pdf, width = W / 72, height = H / 72, family = "Arial",
              bg = "white")
  }

  invisible(render_to(png_open))
  invisible(render_to(pdf_open))

  pp <- png::readPNG(out_png)
})

## Panel B: enrichment of transcription-factor targets among the pathway gene sets
local({
  set.seed(20261206)
  # font sizes (pt): row labels 10.3, column labels 12, k numerals 8.5, ticks 8.5, colourbar title 9

  suppressPackageStartupMessages(library(grid))

  HERE <- "output/FigS10/panels"
  dir.create(HERE, recursive = TRUE, showWarnings = FALSE)
  PD <- "data/FigS10/panelB_plotdata.csv"

  d <- tryCatch(read.csv(PD, fileEncoding = "UTF-8-BOM", stringsAsFactors = FALSE),
                error = function(e) read.csv(PD, stringsAsFactors = FALSE))
  names(d)[1] <- sub("^\ufeff", "", names(d)[1])
  if (!is.logical(d$cell_drawn)) d$cell_drawn <- d$cell_drawn == "True"
  dr <- d[d$cell_drawn == TRUE, ]
  dr <- dr[order(dr$row_order, dr$col_order), ]

  W <- 209.347
  H <- 82.601
  GX0 <- 84.07   # grid left   (1655 px)
  GY0 <- 22.657  # grid top    (446 px)
  CW <- 7.40     # column pitch / cell width  (145.7 px)
  CH <- 9.896    # row pitch / cell height    (194.8 px)

  cols_tab <- unique(d[d$col_order > 0, c("col_order", "TF")])
  cols_tab <- cols_tab[order(cols_tab$col_order), ]
  col_tfs <- cols_tab$col_order
  col_lab <- paste0(cols_tab$TF, " (pos)")

  row_disp <- data.frame(
    row_order = 1:6,
    lines = I(list(
      c("Oxidative Phosphorylation"),
      c("MYC Targets V1"),
      c("Complex IV Assembly"),
      c("Proton Transmembrane Transport"),
      c("Regulation of MITF M Dependent Genes Involved",
        "in Lysosome Biogenesis and Autophagy"),
      c("HSP90 Chaperone Cycle for Steroid Hormone",
        "Receptors Shr in the Presence of Ligand"))),
    color = c("#6A3D9A", "#6A3D9A", "#99580A", "#2D52A8", "#99580A", "#99580A"),
    baseline_td = I(list(c(27.752), c(37.810), c(47.920), c(57.927),
                         c(66.431, 69.667), c(76.540, 79.725))))

  ROW_LAB_X <- 80.97     # right edge of row labels (1594 px)
  COL_LAB_BASE_TD <- 21.23  # first-char baseline of rotated col labels (418 px)
  INK <- "#1A1A1A"
  NUM_WHITE <- "#FCFCFD"
  CB_BORDER <- "#666666"

  # colorbar: x 194.66..197.71 (3832..3891 px), y 26.62..78.03 (524..1536 px)
  CB_X0 <- 194.66; CB_W <- 3.05; CB_YT <- 26.62; CB_YB <- 78.03
  KMAX <- 65
  CB_TICKS <- c(65, 40, 20, 10, 5, 0)
  TICK_LAB_X <- 199.19    # left edge of tick labels (3921 px)
  TICK_MARK_X0 <- 197.97  # 3897 px
  TICK_MARK_X1 <- 198.73  # ~3912 px
  TITLE_LAB <- "overlap genes (n)"
  TITLE_X <- 188.93       # 3719 px
  TITLE_BASE_TD <- 22.42  # baseline (desc bottom 452 px minus descent)
  LUM_TRIG <- 0.46

  YLGANBU <- c("#FFFFD9", "#EDF8B1", "#C7E9B4", "#7FCDBB", "#41B6C4",
               "#1D91C0", "#225EA8", "#253494", "#081D58")
  bar_ramp <- colorRampPalette(YLGANBU, interpolate = "linear")(256)
  cb_col_at_u <- function(u) bar_ramp[1 + round((1 - u) * 255)]  # u from top

  # ---- drawing helpers (grid, mm-precise) -------------------------------------
  # - unrotated just="bottom": the BASELINE sits on the y anchor (no offset)
  # - just="centre" digits: ink centre on the anchor (+-0.03 mm)
  # - rot=90 just=c("left","bottom"): baseline-x on the anchor-x; the string
  #   starts with its first-char baseline 0.27 mm BELOW the y anchor (td)

  td2bu <- function(y) H - y

  draw_board <- function() {
    grid.newpage()
    grid.rect(0, 0, unit(1, "npc"), unit(1, "npc"), gp = gpar(fill = "white",
                                                              col = NA))
    # (x, y) is the left-bottom corner of the rect
    for (r in seq_len(nrow(dr))) {
      x <- GX0 + (dr$col_order[r] - 1) * CW
      yt <- GY0 + (dr$row_order[r] - 1) * CH
      grid.rect(x = unit(x, "mm"), y = unit(td2bu(yt + CH), "mm"),
                width = unit(CW, "mm"), height = unit(CH, "mm"),
                hjust = 0, vjust = 0,
                gp = gpar(fill = dr$cell_fill[r], col = NA))
    }
    # in-cell bold k numerals (ink; white on dark fills)
    for (r in seq_len(nrow(dr))) {
      k <- dr$k_overlap[r]
      fill <- dr$cell_fill[r]
      rgbv <- col2rgb(fill) / 255
      lum <- 0.2126 * rgbv[1] + 0.7152 * rgbv[2] + 0.0722 * rgbv[3]
      col <- if (lum < LUM_TRIG) NUM_WHITE else INK
      xc <- GX0 + (dr$col_order[r] - 0.5) * CW
      yc <- td2bu(GY0 + (dr$row_order[r] - 0.5) * CH)
      grid.text(as.character(k), unit(xc, "mm"), unit(yc + 0.04, "mm"),
                just = "centre", gp = gpar(col = col, fontfamily = "Arial",
                                           fontsize = 8.5, font = 2))
    }
    # row labels: Arial 10pt, right-aligned, explicit per-line baselines
    for (i in seq_len(6)) {
      lab <- row_disp$lines[[i]]
      base <- row_disp$baseline_td[[i]]
      for (j in seq_along(lab)) {
        yb <- td2bu(base[j])
        grid.text(lab[j], unit(ROW_LAB_X, "mm"), unit(yb, "mm"),
                  just = c("right", "bottom"),
                  gp = gpar(col = row_disp$color[i], fontfamily = "Arial",
                            fontsize = 10.3))
      }
    }
    # column labels: Arial 10pt, rotated 90 (reading bottom-up), first-char
    # baseline at COL_LAB_BASE_TD, centered on column (ink-center nudge applied)
    for (j in seq_len(14)) {
      xc <- GX0 + (col_tfs[j] - 0.5) * CW + 0.61
      yb <- td2bu(COL_LAB_BASE_TD + 0.27)   # rotated string start: -0.27 mm
      grid.text(col_lab[j], unit(xc, "mm"), unit(yb, "mm"),
                just = c("left", "bottom"), rot = 90,
                gp = gpar(col = INK, fontfamily = "Arial", fontsize = 12))
    }
    # colorbar: sqrt(0..65) YlGnBu, top = 65
    NB <- 600
    for (b in seq_len(NB)) {
      u0 <- (b - 1) / NB; u1 <- b / NB
      yt <- CB_YT + u0 * (CB_YB - CB_YT)
      yb <- CB_YT + u1 * (CB_YB - CB_YT)
      grid.rect(x = unit(CB_X0, "mm"), y = unit(td2bu(yb), "mm"),
                width = unit(CB_W, "mm"),
                height = unit(yb - yt + 0.004, "mm"),
                hjust = 0, vjust = 0,
                gp = gpar(fill = cb_col_at_u((u0 + u1) / 2), col = NA))
    }
    grid.rect(x = unit(CB_X0, "mm"), y = unit(td2bu(CB_YB), "mm"),
              width = unit(CB_W, "mm"), height = unit(CB_YB - CB_YT, "mm"),
              hjust = 0, vjust = 0,
              gp = gpar(fill = NA, col = CB_BORDER, lwd = 0.55))
    # tick marks + labels (sqrt positions)
    for (k in CB_TICKS) {
      ytd <- CB_YT + (1 - sqrt(k / KMAX)) * (CB_YB - CB_YT)
      grid.lines(x = unit(c(TICK_MARK_X0, TICK_MARK_X1), "mm"),
                 y = unit(rep(td2bu(ytd), 2), "mm"),
                 gp = gpar(col = INK, lwd = 0.55))
      grid.text(as.character(k), unit(TICK_LAB_X, "mm"),
                unit(td2bu(ytd), "mm"),
                just = c("left", "bottom"),
                gp = gpar(col = INK, fontfamily = "Arial", fontsize = 8.5))
    }
    # legend title (Arial 7.2pt, horizontal, left-aligned)
    grid.text(TITLE_LAB, unit(TITLE_X, "mm"),
              unit(td2bu(TITLE_BASE_TD), "mm"),
              just = c("left", "bottom"),
              gp = gpar(col = INK, fontfamily = "Arial", fontsize = 9))
  }

  # ---- outputs (PNG 300 dpi + PDF pair) ---------------------------------------
  STEM <- "panelB_TF_pathway"
  DPI_PNG <- 500
  w_px <- round(W / 25.4 * DPI_PNG)
  h_px <- round(H / 25.4 * DPI_PNG)

  ragg::agg_png(file.path(HERE, paste0(STEM, ".png")), width = w_px,
                height = h_px, units = "px", res = DPI_PNG, background = "white")
  draw_board()
  dev.off()

  cairo_pdf(file.path(HERE, paste0(STEM, ".pdf")), width = W / 25.4,
            height = H / 25.4, family = "Arial")
  draw_board()
  dev.off()
})

## Panel C: ligand-receptor interaction strength per donor
local({
  set.seed(20261206)
  # font sizes (pt): row labels 10.8, value labels 9.6, headers 15.4, donor labels 12.4,
  # ticks 9.6, axis titles 9.7, colourbar title 10.1, note 9.75

  suppressPackageStartupMessages(library(grid))

  HERE <- "output/FigS10/panels"
  dir.create(HERE, recursive = TRUE, showWarnings = FALSE)
  CSV <- "data/FigS10/panelC_plotdata.csv"

  STEM <- "panelC_LR_heatmap"

  COL_PD    <- "#BC3C29"
  COL_NPH   <- "#0072B5"
  COL_INK   <- "#1A1A1A"
  COL_MISS  <- "#B7BEC4"   # missing donor (no nuclei != zero)
  VMAX      <- 35.0

  YlOrRd <- c("#FFFFCC", "#FFEDA0", "#FED976", "#FEB24C", "#FD8D3C",
              "#FC4E2A", "#E31A1C", "#BD0026", "#800026")
  ramp <- colorRamp(YlOrRd, space = "rgb", interpolate = "linear")
  heat_col <- function(v) {
    t <- pmin(pmax(v / VMAX, 0), 1)
    m <- ramp(t)
    rgb(m[, 1], m[, 2], m[, 3], maxColorValue = 255)
  }

  d <- read.csv(CSV, stringsAsFactors = FALSE)
  DON <- c(sprintf("PD%d", 1:11), sprintf("NPH%d", 1:6))

  num_list <- function(s, n) {
    # R strsplit drops a trailing empty field when the string ends with the
    # delimiter ("a|b|" -> "a","b"); append a sentinel so interior empties
    # (missing donors) survive, then take exactly n fields.
    parts <- strsplit(paste0(s, "|~"), "|", fixed = TRUE)
    lapply(parts, function(p) {
      p <- trimws(p[seq_len(n)])
      out <- rep(NA_real_, length(p))
      ok <- nzchar(p)
      out[ok] <- as.numeric(p[ok])
      out
    })
  }
  pd_vals  <- num_list(d$pd_donor_agg,  11)
  nph_vals <- num_list(d$nph_donor_agg, 6)
  vals_mat <- do.call(rbind, lapply(seq_len(20), function(i) c(pd_vals[[i]], nph_vals[[i]])))
  colnames(vals_mat) <- DON

  PXM <- 25.4 / 500
  mm  <- function(px) px * PXM

  Wpx <- 3764; Hpx <- 3514
  Wmm <- mm(Wpx); Hmm <- mm(Hpx)

  AX0 <- 785; AX1 <- 1546               # bar value axis 0..35
  AXW <- (AX1 - AX0) / VMAX             # px per unit = 21.743
  AXY <- 3305                           # axis line top row (line 3305..3309)

  ROWTOP <- c(249, 391, 533, 674, 816, 958, 1100,          # receive block
              1401, 1542, 1684, 1826, 1968, 2109, 2251,    # send block
              2393, 2535, 2677, 2818, 2960, 3102)
  CELLH <- 116.5
  COLL  <- c(1705, 1799, 1892, 1986, 2079, 2173, 2266, 2360,
             2453, 2547, 2640, 2734, 2827, 2921, 3014, 3108, 3201)
  CELLW <- 89
  BANDY0 <- 206; BANDY1 <- 232          # group band rows
  PDBANDX <- c(1703, 2724); NPHBANDX <- c(2737, 3291)

  CBX0 <- 3453; CBX1 <- 3514            # colorbar
  CBY0 <- 236;  CBY1 <- 1928

  F_ROW    <- 10.8   # row labels (cap 51 px)
  F_VAL    <- 9.6    # bar value labels (cap 38 px)
  F_HDR    <- 15.4    # segment headers, bold (cap 61 px)
  F_DONOR  <- 12.4     # rotated donor names (cap 49 px)
  F_TICK   <- 9.6    # axis + colorbar tick labels (cap 38 px)
  F_AXT    <- 9.7    # axis title
  F_CBT    <- 10.1    # colorbar title (cap 40 px)
  F_NT     <- 9.75     # "not tested" (cap 39 px)

  # ---------------- device ----------------------------------------------------
  png_path <- file.path(HERE, paste0(STEM, ".png"))
  pdf_path <- file.path(HERE, paste0(STEM, ".pdf"))
  png500_path <- file.path(HERE, paste0(STEM, "_500dpi.png"))

  draw <- function() {
    y_of <- function(pyt) mm(Hpx - pyt)      # top-based py -> grid y (mm, up)
    rect_px <- function(x0, x1, pyt, pyb, fill, col = NA, lwd = 1) {
      grid.rect(x = unit(mm(x0), "mm"), y = unit(y_of(pyt), "mm"),
                width = unit(mm(x1 - x0), "mm"), height = unit(mm(pyb - pyt), "mm"),
                just = c("left", "top"),
                gp = gpar(fill = fill, col = col, lwd = lwd))
    }
    text_px <- function(x, py, s, size, col = COL_INK, just = c("center", "center"),
                        rot = 0, fontface = "plain") {
      grid.text(s, x = unit(mm(x), "mm"), y = unit(y_of(py), "mm"),
                just = just, rot = rot,
                gp = gpar(col = col, fontsize = size, fontfamily = "Arial",
                          fontface = fontface))
    }

    # segment headers (bold, left-anchored at bar axis start)
    text_px(AX0, 92, "SST as receiver", F_HDR, just = c("left", "top"),
            fontface = "bold")
    text_px(AX0, 1272, "SST as sender", F_HDR, just = c("left", "top"),
            fontface = "bold")

    # donor group bands (PD red | NPH blue)
    rect_px(PDBANDX[1], PDBANDX[2], BANDY0, BANDY1, COL_PD)
    rect_px(NPHBANDX[1], NPHBANDX[2], BANDY0, BANDY1, COL_NPH)

    for (j in seq_len(17)) {
      xc <- (COLL[j] + CELLW / 2) - 7
      text_px(xc, (10 + 187) / 2, DON[j], F_DONOR, rot = 90)
    }

    # rows: label, bars, value labels, heat cells
    for (i in seq_len(20)) {
      bt <- ROWTOP[i]
      yc <- bt + CELLH / 2
      text_px(746, yc, d$counterpart[i], F_ROW, just = c("right", "center"))
      m_pd <- d$mean_PD[i]; m_nph <- d$mean_NPH[i]
      # red bar (top): y bt-2..bt+48 ; blue bar: bt+69..bt+119 ; height 50 px
      rect_px(AX0, AX0 + max(m_pd * AXW, 0.05), bt - 2, bt + 48, COL_PD)
      rect_px(AX0, AX0 + max(m_nph * AXW, 0.05), bt + 69, bt + 119, COL_NPH)
      text_px(AX0 + m_pd * AXW + 16, bt + 23, sprintf("%.1f", m_pd), F_VAL, COL_PD,
              just = c("left", "center"))
      text_px(AX0 + m_nph * AXW + 16, bt + 94, sprintf("%.1f", m_nph), F_VAL, COL_NPH,
              just = c("left", "center"))
      for (j in seq_len(17)) {
        v <- vals_mat[i, j]
        fill <- if (is.na(v)) COL_MISS else heat_col(v)
        rect_px(COLL[j], COLL[j] + CELLW, bt + 0.25, bt + CELLH - 0.25, fill)
      }
    }

    grid.lines(x = unit(c(mm(AX0), mm(AX1)), "mm"),
               y = unit(rep(y_of(AXY + 5), 2), "mm"),
               gp = gpar(col = COL_INK, lwd = 0.72))
    for (v in seq(0, 35, 5)) {
      text_px(AX0 + v * AXW, 3364, format(v), F_TICK)
    }
    text_px((AX0 + AX1) / 2 + 1, 3457, "LR interaction strength", F_AXT)

    nslab <- 400
    for (k in seq_len(nslab)) {
      v_mid <- VMAX * (1 - (k - 0.5) / nslab)
      pyt <- CBY0 + (CBY1 - CBY0) * (k - 1) / nslab
      pyb <- CBY0 + (CBY1 - CBY0) * k / nslab + 0.6
      rect_px(CBX0, CBX1, pyt, pyb, heat_col(v_mid))
    }
    for (v in c(0, 10, 20, 30)) {
      yy <- CBY1 - (v / VMAX) * (CBY1 - CBY0)
      grid.lines(x = unit(c(mm(CBX1), mm(CBX1 + 14)), "mm"),
                 y = unit(rep(y_of(yy), 2), "mm"), gp = gpar(col = COL_INK, lwd = 0.6))
      text_px(CBX1 + 26, yy, format(v), F_TICK, just = c("left", "center"))
    }
    text_px(3519, 110.5, "LR interaction", F_CBT)
    text_px(3519, 183.0, "strength", F_CBT)

    # "not tested" legend
    rect_px(3359, 3403, 2096, 2155, COL_MISS)
    text_px(3435, 2123.5, "not tested", F_NT, just = c("left", "center"))
  }

  png_w300 <- round(Wpx * 300 / 500); png_h300 <- round(Hpx * 300 / 500)
  if (requireNamespace("ragg", quietly = TRUE)) {
    ragg::agg_png(png_path, width = png_w300, height = png_h300,
                  units = "px", res = 300, background = "white")
    grid.newpage()
    pushViewport(viewport(width = unit(Wmm, "mm"), height = unit(Hmm, "mm"),
                          xscale = c(0, Wmm), yscale = c(0, Hmm)))
    draw()
    popViewport()
    dev.off()
  } else {
    png(png_path, width = png_w300, height = png_h300, units = "px", res = 300,
        type = "cairo", bg = "white")
    grid.newpage()
    pushViewport(viewport(width = unit(Wmm, "mm"), height = unit(Hmm, "mm")))
    draw()
    popViewport()
    dev.off()
  }

  if (requireNamespace("ragg", quietly = TRUE)) {
    ragg::agg_png(png500_path, width = Wpx, height = Hpx,
                  units = "px", res = 500, background = "white")
    grid.newpage()
    pushViewport(viewport(width = unit(Wmm, "mm"), height = unit(Hmm, "mm")))
    draw()
    popViewport()
    dev.off()
  } else {
    png(png500_path, width = Wpx, height = Hpx, units = "px", res = 500,
        type = "cairo", bg = "white")
    grid.newpage()
    pushViewport(viewport(width = unit(Wmm, "mm"), height = unit(Hmm, "mm")))
    draw()
    popViewport()
    dev.off()
  }

  # PDF pair (same physical size)
  cairo_pdf(pdf_path, width = Wpx / 500, height = Hpx / 500)
  grid.newpage()
  pushViewport(viewport(width = unit(Wmm, "mm"), height = unit(Hmm, "mm")))
  draw()
  popViewport()
  dev.off()
})

## Panel D: ligand-receptor interactions between cell types (chord diagrams)
draw_chord <- function(board, dev_pdf = FALSE) {
  set.seed(20261206)
  # font sizes (pt): names 12, ticks 8.5, note 9.4

  SRC <- "data/FigS10"
  OUT <- "output/FigS10/panels"
  dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

  STEM <- paste0("panelD_chord_", board)

  pd <- read.csv(file.path(SRC, paste0(STEM, "_plotdata.csv")),
                 stringsAsFactors = FALSE, check.names = FALSE)
  lab <- read.csv(file.path(SRC, paste0(STEM, "_labels.csv")),
                  stringsAsFactors = FALSE, check.names = FALSE)

  W_MM <- 177.8; H_MM <- 225.0
  CX <- 89.0; CY <- 120.0
  R_ATT <- 52.0
  BAND_W <- 8.6
  NOTCH_DEPTH <- 3.0
  VMAX <- unique(pd$vmax)[1]

  BAND_HEX <- c("L2.3.CUX2" = "#83A95D", "L3.5.RORB" = "#77793E",
                "L5.6.THEMIS" = "#E69100", "L5.6.TLE4" = "#267E26",
                "PV" = "#9FB8DB", "SST" = "#4179A1", "VIP" = "#1A1C93",
                "ID2" = "#8D95B0", "LAMP5.NOS1" = "#5EBAB9", "CCK.RELN" = "#4D0E81",
                "Astro.SERPINI2" = "#AE95C6", "Oligos.MOL" = "#F0D284",
                "OPCs" = "#AC607B", "Microglia.homeostatic" = "#CA8B48",
                "BAMs" = "#DEC121", "Endothelial" = "#87A0B3")
  COL_INK <- "#1A1A1A"
  LEADER_GRAY <- "#C8CDD2"
  MINUS <- "\u2212"

  sans_f <- if (dev_pdf) "Helvetica" else "Arial"
  serif_f <- if (dev_pdf) "Times" else "Times New Roman"

  cosd <- function(d) cos(d * pi / 180)
  sind <- function(d) sin(d * pi / 180)
  atand <- function(y, x) atan2(y, x) * 180 / pi

  pol <- function(r, theta_deg) {
    c(CX + r * cosd(theta_deg), CY + r * sind(theta_deg))   # page coords, y down
  }

  # leaf ribbon: two quadratic bezier sides (control = circle center), end chords at R_ATT
  leaf_ribbon <- function(a1, w1, a2, w2, n = 48) {
    p0 <- pol(R_ATT, a1 - w1); p1 <- pol(R_ATT, a2 - w2)
    p2 <- pol(R_ATT, a2 + w2); p3 <- pol(R_ATT, a1 + w1)
    tt <- seq(0, 1, length.out = n)
    side_a <- cbind((1 - tt)^2 * p0[1] + 2 * tt * (1 - tt) * CX + tt^2 * p1[1],
                    (1 - tt)^2 * p0[2] + 2 * tt * (1 - tt) * CY + tt^2 * p1[2])
    side_b <- cbind((1 - tt)^2 * p3[1] + 2 * tt * (1 - tt) * CX + tt^2 * p2[1],
                    (1 - tt)^2 * p3[2] + 2 * tt * (1 - tt) * CY + tt^2 * p2[2])
    rbind(side_a, side_b[n:1, ])
  }

  notched_verts <- function(verts, slot, w_deg, t_deg, depth = NOTCH_DEPTH) {
    n <- nrow(verts) %/% 2
    r_B <- R_ATT - depth
    side_a <- verts[1:n, , drop = FALSE]           # p0 -> p1
    rad_a <- sqrt((side_a[, 1] - CX)^2 + (side_a[, 2] - CY)^2)
    ks <- which(rad_a <= r_B + 1e-12)
    k <- max(ks)
    s <- (r_B - rad_a[k]) / (rad_a[k + 1] - rad_a[k])
    Bm <- side_a[k, ] + s * (side_a[k + 1, ] - side_a[k, ])
    side_b <- verts[(n + 1):(2 * n), , drop = FALSE]  # p2 -> p3
    rad_b <- sqrt((side_b[, 1] - CX)^2 + (side_b[, 2] - CY)^2)
    js <- which(rad_b <= r_B + 1e-12)
    j <- min(js)
    s2 <- (r_B - rad_b[j - 1]) / (rad_b[j] - rad_b[j - 1])
    Bp <- side_b[j - 1, ] + s2 * (side_b[j, ] - side_b[j - 1, ])
    chord_pt <- function(a) pol(R_ATT * cosd(w_deg) / cosd(a - slot), a)
    Tm <- chord_pt(slot - t_deg); Tp <- chord_pt(slot + t_deg)
    rbind(side_a[1:k, , drop = FALSE], Bm, Tm, Tp, Bp,
          side_b[j:nrow(side_b), , drop = FALSE])
  }

  arc_spans <- function(half) {
    key <- if (half == "up") "upper_arc" else "lower_arc"
    slotc <- if (half == "up") "upper_slot_center_deg" else "lower_slot_center_deg"
    wh <- if (half == "up") "ribbon_sender_half_width_deg" else "ribbon_receiver_half_width_deg"
    arcs <- unique(pd[[key]])
    out <- list()
    for (a in arcs) {
      sel <- pd[[key]] == a
      lo <- min(pd[sel, slotc] - pd[sel, wh])
      hi <- max(pd[sel, slotc] + pd[sel, wh])
      out[[a]] <- c(lo, hi)
    }
    out
  }

  if (board == "recv") {
    CBAR <- list(x0 = 119.6, x1 = 174.4, y0 = 198.6, y1 = 202.2,
                 note = "LR interaction (PD vs NPH)", note_y = 197.6,
                 tick_top = 203.3)
    lane_names <- list(   # arc = list(text, center angle, half)
      "CCK.RELN"    = list(t = "CCK-RELN",       a = 206.68, half = "up"),
      "VIP"         = list(t = "VIP",            a = 231.32, half = "up"),
      "OPCs"        = list(t = "OPCs",           a = 259.66, half = "up"),
      "LAMP5.NOS1"  = list(t = "LAMP5-NOS1",     a = 312.72, half = "up"),
      "SST"         = list(t = "SST (RECEIVER)", a = 90.00,  half = "lo"))
    callouts <- list(     # text, left x, baseline y, leader from -> to, serif
      list(t = "Oligos-MOL",    x = 30.2,  y = 43.0,  l0 = c(49.5, 44.5),  l1 = c(57.7, 68.4)),
      list(t = "L5/6-THEMIS",   x = 20.1,  y = 69.8,  l0 = c(53.0, 69.5),  l1 = c(61.6, 66.2)),
      list(t = "Endothelial",   x = 90.8,  y = 54.2,  l0 = c(92.0, 54.8),  l1 = c(70.5, 64.0)))
  } else {
    CBAR <- list(x0 = 122.1, x1 = 177.0, y0 = 216.5, y1 = 220.1,
                 note = "LR interaction strength (PD vs NPH)", note_y = 215.3,
                 tick_top = 221.4)
    lane_names <- list(
      "SST"         = list(t = "SST (SENDER)",   a = 270.00, half = "up"),
      "Endothelial" = list(t = "Endothelial",    a = 21.12,  half = "lo"),
      "L5.6.THEMIS" = list(t = "THEMIS",         a = 42.15,  half = "lo"),
      "ID2"         = list(t = "ID2",            a = 58.93,  half = "lo"),
      "VIP"         = list(t = "VIP",            a = 80.96,  half = "lo"),
      "OPCs"        = list(t = "OPCs",           a = 95.76,  half = "lo"),
      "L2.3.CUX2"   = list(t = "CUX2",           a = 108.04, half = "lo"),
      "BAMs"        = list(t = "BAMs",           a = 160.82, half = "lo"),
      "PV"          = list(t = "PV",             a = 143.06, half = "lo"))
    callouts <- list(
      list(t = "Astro-SERPINI2",       x = 21.7,  y = 162.0, l0 = c(52.5, 162.3), l1 = c(52.8, 168.2)),
      list(t = "L3/5-RORB",            x = 33.6,  y = 204.3, l0 = c(54.5, 203.5), l1 = c(62.0, 173.9)),
      list(t = "CCK-RELN",             x = 54.9,  y = 214.6, l0 = c(76.2, 214.2), l1 = c(77.5, 179.2)),
      list(t = "L5/6-TLE4",            x = 84.0,  y = 215.4, l0 = c(95.0, 212.3), l1 = c(89.0, 180.3)),
      list(t = "Microglia-homeostatic", x = 112.2, y = 209.7, l0 = c(112.0, 206.8), l1 = c(108.2, 177.2)))
  }

  FS_NAME <- 12.0
  FS_CO <- 12.0     # callout text
  FS_LAB <- 11.0
  FS_NOTE <- 9.4
  FS_TICK <- 8.5
  R_BASE <- 56.2    # curved-name baseline radius (glyphs run outward)

  # ---- device ----
  win <- W_MM / 25.4; hin <- H_MM / 25.4
  if (dev_pdf) {
    cairo_pdf(file.path(OUT, paste0(STEM, ".pdf")), width = win, height = hin)
  } else {
    png(file.path(OUT, paste0(STEM, ".png")), width = win, height = hin,
        units = "in", res = 300, bg = "white", type = "cairo")
  }
  op <- par(family = sans_f, mar = c(0, 0, 0, 0), xpd = NA, ps = 100)
  CEX <- function(fs) fs / 100   # base ps = 100 -> cex = pt/100
  plot.new()
  plot.window(xlim = c(0, W_MM), ylim = c(H_MM, 0), asp = NA)

  for (i in seq_len(nrow(pd))) {
    w_send <- pd$ribbon_sender_half_width_deg[i]
    w_recv <- pd$ribbon_receiver_half_width_deg[i]
    verts <- leaf_ribbon(pd$upper_slot_center_deg[i], w_send,
                         pd$lower_slot_center_deg[i], w_recv)
    nv <- notched_verts(verts, pd$lower_slot_center_deg[i], w_recv, pd$tip_half_deg[i])
    col <- pd$edge_color_hex[i]
    polygon(nv[, 1], nv[, 2], col = col, border = col, lwd = 0.57)
  }

  # ---- band arcs ----
  for (half in c("up", "lo")) {
    for (a in names(arc_spans(half))) {
      sp <- arc_spans(half)[[a]]
      nseg <- max(8, ceiling(abs(sp[2] - sp[1]) / 1.5))
      th <- seq(sp[1], sp[2], length.out = nseg)
      xs <- c(CX + (R_ATT + BAND_W) * cosd(th), CX + R_ATT * cosd(rev(th)))
      ys <- c(CY + (R_ATT + BAND_W) * sind(th), CY + R_ATT * sind(rev(th)))
      polygon(xs, ys, col = BAND_HEX[[a]], border = "white", lwd = 0.71)
    }
  }

  # ---- leader lines + radial L and R labels ----
  for (k in seq_len(nrow(lab))) {
    ang <- lab$angle_deg[k]; r0 <- lab$radius_start_mm[k]
    p_in <- pol(R_ATT + BAND_W, ang); p0 <- pol(r0, ang)
    segments(p_in[1], p_in[2], p0[1], p0[2], col = LEADER_GRAY, lwd = 0.43)
    rot <- (360 - ang) %% 360
    adj <- c(0, 0.5)
    if (rot > 90 && rot <= 270) { rot <- rot - 180; adj <- c(1, 0.5) }
    text(p0[1], p0[2], lab$text[k], srt = rot, adj = adj, vfont = NULL,
         family = sans_f, cex = CEX(FS_LAB),
         font = if (lab$fontweight[k] == "bold") 2 else 1, col = COL_INK)
  }

  for (key in names(lane_names)) {
    nm <- lane_names[[key]]
    ch <- strsplit(nm$t, "")[[1]]
    family <- serif_f
    cex <- CEX(FS_NAME)
    wmm <- strwidth(ch, units = "user", family = family, cex = cex,
                    font = 1)
    total <- sum(wmm)
    s <- cumsum(wmm) - wmm / 2 - total / 2      # char center offsets from string center
    flip <- nm$half == "lo"
    for (ci in seq_along(ch)) {
      off_deg <- (s[ci] / R_BASE) * 180 / pi
      th <- if (flip) nm$a - off_deg else nm$a + off_deg
      p <- pol(R_BASE, th)
      srt <- atand(-cosd(th), -sind(th))         # glyph up = radially outward
      text(p[1], p[2], ch[ci], srt = srt, adj = c(0.5, 0.5), family = family,
           cex = cex, font = 1, col = "white")
    }
  }

  # ---- black callouts + leaders ----
  for (co in callouts) {
    segments(co$l0[1], co$l0[2], co$l1[1], co$l1[2], col = COL_INK, lwd = 0.6)
    text(co$x, co$y, co$t, adj = c(0, 0), family = serif_f, cex = CEX(FS_CO),
         font = 1, col = COL_INK)
  }

  # ---- colorbar bottom-right ----
  cb <- CBAR
  nseg <- 140
  ramp <- colorRampPalette(c("#7F3B08", "#B35806", "#E08214", "#FDB863", "#FEE0B6",
                             "#F7F7F7", "#D8DAEB", "#B2ABD2", "#8073AC", "#54278F",
                             "#2D004B"))(nseg + 1)
  for (i2 in seq_len(nseg)) {
    t0 <- (i2 - 1) / nseg
    x0 <- cb$x0 + t0 * (cb$x1 - cb$x0)
    rect(x0, cb$y0, x0 + (cb$x1 - cb$x0) / nseg + 0.05, cb$y1,
         col = ramp[i2 + 1], border = NA)
  }
  rect(cb$x0, cb$y0, cb$x1, cb$y1, border = COL_INK, lwd = 0.57)
  for (v in c(-12, -8, -4, 0, 4, 8, 12)) {
    xx <- cb$x0 + (v + VMAX) / (2 * VMAX) * (cb$x1 - cb$x0)
    segments(xx, cb$y1, xx, cb$y1 + 0.8, col = COL_INK, lwd = 0.43)
    lab_v <- if (v < 0) paste0(MINUS, abs(v)) else as.character(v)
    text(xx, cb$y1 + 1.1, lab_v, adj = c(0.5, 1), family = sans_f,
         cex = CEX(FS_TICK), col = COL_INK)
  }
  text((cb$x0 + cb$x1) / 2, cb$note_y, cb$note, adj = c(0.5, 0), family = sans_f,
       cex = CEX(FS_NOTE), col = COL_INK)
  invisible(dev.off())
}
draw_chord("recv")
draw_chord("recv", dev_pdf = TRUE)
draw_chord("send")
draw_chord("send", dev_pdf = TRUE)

## Panel E: donor-level ligand-receptor product for the highlighted pairs (boxplots)
local({
  set.seed(20261206)
  FS <- 1.25  # text enlargement factor for all text classes
  suppressPackageStartupMessages({
    library(grid)
    library(ragg)
  })

  PD_CSV <- "data/FigS10/panelE_plotdata.csv"
  OUT_DIR <- "output/FigS10/panels"
  dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
  STEM <- "panelE_LR_pair_boxplots"

  df <- read.csv(PD_CSV, encoding = "UTF-8", check.names = FALSE, stringsAsFactors = FALSE)

  PAIRS <- c("SEMA6C_PLXNA1_SST_L3.5.RORB",   # panel 1 (leftmost)
             "SEMA6C_PLXNA1_SST_L2.3.CUX2",   # panel 2 (true-zero hollow cell)
             "SEMA4G_PLXNB2_Oligos.MOL_SST",  # panel 3
             "SEMA4G_PLXNB2_OPCs_SST")        # panel 4

  for (pid in PAIRS) for (ln in c("PD", "NPH")) {
    sl <- df[df$pair_id == pid & df$track == ln, ]
  }

  W_PX <- 7363; H_PX <- 2009; DPI <- 300
  PITCH   <- 1846.5
  TXT_DX  <- 84           # title/sub left edge offset from panel origin
  SPINE_DX <- 315         # left spine x offset
  AX_LEN  <- 1378         # bottom axis length
  SPINE_TOP <- 424        # y of value 20
  AX_Y    <- 1801         # y of value 0 (axis line)
  K_PX    <- 68.9         # px per y unit
  PD_DX   <- 295.5
  NPH_DX  <- 1083
  BOX_HW  <- 160          # box half width
  CAP_HW  <- 24.5         # whisker cap half width
  CAP_T   <- 10           # whisker cap thickness
  MED_T   <- 15           # median band thickness
  LN_T    <- 6            # spine/axis/whisker line thickness
  BOX_LN  <- 5            # box border thickness
  R_PX    <- 22.5         # donor point radius
  JIT_PX  <- K_PX / 3.375
  BH_X    <- c(987, 2913, 4870, 6582)
  BH_BASE <- c(576, 553, 565, 596)

  COL_INK   <- "#1A1A1A"; COL_MUTED <- "#555D66"; COL_HOLLOW <- "#8D96A0"
  COL_PD <- "#BC3C29"; COL_NPH <- "#0072B5"; COL_PDT <- "#F6E2E0"; COL_NPT <- "#DCE9F4"
  FAM <- "Arial"

  lwd_px <- function(px) px * 0.32   # grid lwd ~ 1/96 in at 300 dpi -> px*96/300
  fs_px  <- function(px_cap, ratio = 0.716) px_cap / ratio * 72 / DPI  # cap px -> pt

  FS_TITLE <- fs_px(72) * FS      # 24.1 pt bold
  FS_SUB   <- fs_px(62) * FS      # 20.6 pt
  FS_BH    <- fs_px(56) * FS      # 18.8 pt
  FS_TICK  <- fs_px(56) * FS      # 18.8 pt
  FS_LANE  <- fs_px(60) * FS      # 20.2 pt bold
  FS_YT    <- 16.5 * FS

  TICKS <- seq(0, 20, by = 5)

  # grid.text has no "baseline" justification; use just="bottom" (layout box bottom =
  # baseline - descent) and compensate with Arial descent 0.212 em.
  txt_bl <- function(s, x_px, ybase_px, fs_pt, gp) {
    desc_px <- 0.212 * fs_pt * DPI / 72
    grid.text(s, x = unit(x_px, "native"),
              y = unit(H_PX - (ybase_px + desc_px), "native"),
              just = c("left", "bottom"), gp = gp)
  }

  txt_bl_r <- function(s, x_px, ybase_px, fs_pt, gp) {
    desc_px <- 0.212 * fs_pt * DPI / 72
    grid.text(s, x = unit(x_px, "native"),
              y = unit(H_PX - (ybase_px + desc_px), "native"),
              just = c("right", "bottom"), gp = gp)
  }

  draw_panel <- function(k, sub) {
    base <- k * PITCH
    sp <- SPINE_DX + base                    # spine x
    tx <- TXT_DX + base                      # title/sub left x
    ax_end <- sp + AX_LEN
    r0 <- sub[1, ]
    cxl <- c(PD = sp + PD_DX, NPH = sp + NPH_DX)
    stk <- c(PD = COL_PD, NPH = COL_NPH)
    tint <- c(PD = COL_PDT, NPH = COL_NPT)

    yv <- function(v) H_PX - (AX_Y - v * K_PX)   # value -> grid native y

    # spines (left: v=20..0; bottom axis)
    grid.lines(x = unit(rep(sp, 2), "native"),
               y = unit(H_PX - c(SPINE_TOP, AX_Y + LN_T / 2), "native"),
               gp = gpar(col = COL_INK, lwd = lwd_px(LN_T), lineend = "butt"))
    grid.lines(x = unit(c(sp, ax_end), "native"), y = unit(H_PX - AX_Y, "native"),
               gp = gpar(col = COL_INK, lwd = lwd_px(LN_T), lineend = "butt"))
    # ticks + labels
    for (tv in TICKS) {
      yy <- AX_Y - tv * K_PX
      grid.rect(x = unit(sp - 40, "native"), y = unit(H_PX - (yy + 3), "native"),
                width = unit(34, "native"), height = unit(6, "native"),
                hjust = 0, vjust = 0, gp = gpar(fill = COL_INK, col = NA))
      txt_bl_r(sprintf("%d", tv), sp - 51, yy + 18, FS_TICK,
               gpar(fontfamily = FAM, fontsize = FS_TICK, col = COL_INK))
    }
    # rotated y-axis title
    grid.text("donor LR product (log1pCPM pseudobulk)",
              x = unit(sp - 167.5, "native"), y = unit(H_PX - 1060.5, "native"),
              rot = 90, just = "center",
              gp = gpar(fontfamily = FAM, fontsize = FS_YT, col = COL_INK))
    txt_bl(r0$panel_title, tx, 170, FS_TITLE,
           gpar(fontfamily = FAM, fontsize = FS_TITLE, col = COL_INK, fontface = "bold"))
    txt_bl(r0$panel_sub, tx + 2, 268, FS_SUB,
           gpar(fontfamily = FAM, fontsize = FS_SUB, col = COL_MUTED))
    txt_bl(paste0("BH padj ", r0$bh_label), BH_X[k + 1], BH_BASE[k + 1], FS_BH,
           gpar(fontfamily = FAM, fontsize = FS_BH, col = COL_INK))

    for (ln in c("PD", "NPH")) {
      sl <- sub[sub$track == ln, ]
      cx <- cxl[[ln]]; stroke <- stk[[ln]]
      q1 <- sl$box_q1[1]; med <- sl$box_median[1]; q3 <- sl$box_q3[1]
      wlo <- sl$box_whisker_lo[1]; whi <- sl$box_whisker_hi[1]
      # whisker line + caps (z3, under box fill edge but over axis region)
      grid.lines(x = unit(rep(cx, 2), "native"),
                 y = unit(H_PX - c(AX_Y - whi * K_PX, AX_Y - wlo * K_PX), "native"),
                 gp = gpar(col = stroke, lwd = lwd_px(LN_T), lineend = "butt"))
      for (wv in c(wlo, whi)) {
        grid.rect(x = unit(cx - CAP_HW, "native"),
                  y = unit(H_PX - (AX_Y - wv * K_PX + CAP_T / 2), "native"),
                  width = unit(2 * CAP_HW, "native"), height = unit(CAP_T, "native"),
                  hjust = 0, vjust = 0, gp = gpar(fill = stroke, col = NA))
      }
      # box (fill + border) then median band
      y_q3 <- AX_Y - q3 * K_PX; y_q1 <- AX_Y - q1 * K_PX
      grid.rect(x = unit(cx - BOX_HW, "native"), y = unit(H_PX - y_q3, "native"),
                width = unit(2 * BOX_HW, "native"), height = unit(y_q1 - y_q3, "native"),
                hjust = 0, vjust = 0,
                gp = gpar(fill = tint[[ln]], col = stroke, lwd = lwd_px(BOX_LN)))
      grid.rect(x = unit(cx - BOX_HW, "native"),
                y = unit(H_PX - (AX_Y - med * K_PX + MED_T / 2), "native"),
                width = unit(2 * BOX_HW, "native"), height = unit(MED_T, "native"),
                hjust = 0, vjust = 0, gp = gpar(fill = stroke, col = NA))
      px <- cx + sl$jitter_dx_mm * JIT_PX
      py <- H_PX - (AX_Y - sl$donor_pb_prod * K_PX)
      hollow <- sl$glyph == "hollow"
      if (any(!hollow)) {
        grid.circle(x = unit(px[!hollow], "native"), y = unit(py[!hollow], "native"),
                    r = unit(R_PX, "native"),
                    gp = gpar(fill = sl$fill_hex[!hollow], col = NA))
      }
      if (any(hollow)) {
        grid.circle(x = unit(px[hollow], "native"), y = unit(py[hollow], "native"),
                    r = unit(R_PX, "native"),
                    gp = gpar(fill = "white", col = COL_HOLLOW, lwd = lwd_px(LN_T)))
      }
      desc_ln <- 0.212 * FS_LANE * DPI / 72
      grid.text(ln, x = unit(cx, "native"), y = unit(H_PX - (1894 + desc_ln), "native"),
                just = c("center", "bottom"),
                gp = gpar(fontfamily = FAM, fontsize = FS_LANE, col = stroke,
                          fontface = "bold"))
    }
  }

  draw_strip <- function() {
    grid.newpage()
    pushViewport(viewport(w = unit(1, "npc"), h = unit(1, "npc"),
                          xscale = c(0, W_PX), yscale = c(0, H_PX)))
    grid.rect(x = unit(0, "native"), y = unit(0, "native"),
              width = unit(W_PX, "native"), height = unit(H_PX, "native"),
              hjust = 0, vjust = 0, gp = gpar(fill = "white", col = NA))
    for (k in seq_len(4) - 1L) {
      draw_panel(k, df[df$pair_id == PAIRS[k + 1], ])
    }
    popViewport()
  }

  png_path <- file.path(OUT_DIR, paste0(STEM, ".png"))
  pdf_path <- file.path(OUT_DIR, paste0(STEM, ".pdf"))
  agg_png(png_path, width = W_PX / DPI, height = H_PX / DPI, units = "in",
          res = DPI, background = "white")
  draw_strip()
  invisible(dev.off())
  cairo_pdf(pdf_path, width = W_PX / DPI, height = H_PX / DPI, bg = "white")
  draw_strip()
  invisible(dev.off())
})

## Panel F: pathway scores against clinical measures (dot grid)
local({
  set.seed(20261206)
  # header 14 pt (15 pt would collide the 'duration' and 'Hoehn and Yahr' labels); legend 10.5 pt

  SRC <- "data/FigS10/panelF_plotdata.csv"
  OUT  <- "output/FigS10"
  dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

  STEM <- "panelF_pathway_clinical_dotgrid"

  ## ---------------- canvas ----------------
  DPI  <- 500
  W_PX <- 4469L; H_PX <- 4050L
  W_MM <- W_PX / DPI * 25.4   # 226.9852
  H_MM <- H_PX / DPI * 25.4   # 205.7400

  INK <- "#1A1A1A"; RING <- "#454A4F"
  RED <- "#BC3C29"; BLU <- "#0072B5"
  DB_HEX <- c(HALLMARK = "#6A3D9A", REACTOME = "#99580A",
              GO_BP = "#2D52A8", KEGG_MEDICUS = "#0E7A52")
  DB_CODE <- c(H = "HALLMARK", R = "REACTOME", G = "GO_BP", K = "KEGG_MEDICUS")

  dat <- read.csv(SRC, stringsAsFactors = FALSE, check.names = FALSE)
  PROTON <- "GO_BP.GOBP_PROTON_TRANSMEMBRANE_TRANSPORT"
  SCALES <- c("disease_duration", "hoehn_yahr", "moca", "updrs3_off")
  disp <- dat[dat$pathway != PROTON, ]          # 19 x 4 = 76 displayed cells
  pws <- unique(disp$pathway)                   # csv row order minus Proton

  ## size legend refs = q10/50/90 of |rho| over the 76 displayed cells
  refs <- round(quantile(abs(disp$rho), probs = c(0.10, 0.50, 0.90),
                         names = FALSE, type = 7), 2)

  ## stars = BH80 family q < 0.05 on the displayed cells
  star_i <- which(disp$q_BH80 < 0.05)

  COL_X  <- c(119.17, 143.17, 167.17, 191.18)
  ROW_Y0 <- 21.10; ROW_PITCH <- 10.0          # 19 dot rows
  row_y <- function(i) ROW_Y0 + ROW_PITCH * (i - 1)
  SIZE_K <- 4.0                               # r_mm = SIZE_K*sqrt(|rho|)

  ## cols: text, db, right_mm (ink right edge), cy_mm (ink center)
  lab_lines <- data.frame(
    text = c(
      "Oxidative Phosphorylation",
      "MYC Targets V1",
      "Mitochondrial Translation",
      "Complex IV Assembly",
      "Proton Transmembrane Transport",
      "Midbrain Development",
      "Regulation of Lysosomal Lumen PH",
      "Intracellular Iron Ion Homeostasis",
      "Regulation of MITF M Dependent Genes Involved",
      "in Lysosome Biogenesis and Autophagy",
      "Cellular Response to Unfolded Protein",
      "PINK1 PRKN Mediated Mitophagy",
      "Regulation of Response to",
      "Endoplasmic Reticulum Stress",
      "Chaperone Mediated Autophagy",
      "Regulation of Synaptic Vesicle Endocytosis",
      "HSP90 Chaperone Cycle for Steroid Hormone",
      "Receptors Shr in the Presence of Ligand",
      "Response to Metal Ion",
      "Response to Oxidative Stress",
      "Complex III Assembly",
      "Detoxification of Reactive Oxygen Species",
      "Variant Mutation Caused Aberrant ABETA",
      "to Anterograde Axonal Transport"),
    db = c("H","H","R","R","G","G","G","G","R","R","G","R","G","G","R","G",
           "R","R","G","G","R","R","K","K"),
    right_mm = c(111.100,110.489,111.100,111.354,111.354,111.354,109.678,
                 111.202,109.678,111.354,111.100,109.981,109.880,111.202,
                 111.354,111.202,109.830,111.047,111.100,111.202,111.354,
                 111.202,110.033,111.354),
    cy_mm = c(21.347,30.832,39.776,49.682,59.079,68.527,77.926,86.918,
              94.437,99.135,106.200,115.644,122.731,127.380,134.468,143.917,
              150.982,155.651,162.763,172.148,181.610,191.008,197.581,202.771),
    dx_mm = rep(0, 24), dy_mm = rep(0, 24), stringsAsFactors = FALSE)

  hdr_lines <- data.frame(
    text = c("Disease","duration","(years)",
             "Hoehn and","Yahr stage",
             "MoCA",
             "UPDRS part","III (OFF","medication)"),
    cx_mm = c(120.92,121.11,120.81, 144.62,145.75, 165.64, 191.16,191.00,190.98),
    cy_mm = c(4.982,8.687,12.573, 4.982,8.810, 4.847, 4.708,8.810,12.725),
    dx_mm = rep(0, 9), dy_mm = rep(0, 9), stringsAsFactors = FALSE)

  ## font sizes (pt)
  PT_LAB <- 14.0; PT_HDR <- 14.0; PT_LEG <- 10.5

  ## ---------------- draw helpers ----------------
  circle_poly <- function(cx, cy, r, n = 480) {
    th <- seq(0, 2 * pi, length.out = n)
    list(x = cx + r * cos(th), y = cy + r * sin(th))
  }
  draw_dot <- function(cx, cy, r, col) {
    p <- circle_poly(cx, cy, r)
    polygon(p$x, p$y, border = NA, col = col, xpd = NA)
  }
  draw_ring <- function(cx, cy, r, stroke_mm) {
    p1 <- circle_poly(cx, cy, r)
    polygon(p1$x, p1$y, border = NA, col = RING, xpd = NA)
    p2 <- circle_poly(cx, cy, max(r - stroke_mm / 2, 0.01))
    polygon(p2$x, p2$y, border = NA, col = "white", xpd = NA)
  }
  ## 6-spoke asterisk = 3 bars at 30/90/150 deg, projecting caps (rect polygons)
  draw_star <- function(cx, cy, half, stroke_mm, col) {
    ext <- stroke_mm / 2
    for (ang in c(90, 30, 150)) {
      a <- ang * pi / 180
      ux <- cos(a); uy <- sin(a)   # y axis is inverted on canvas; symmetric anyway
      vx <- -uy;   vy <- ux
      xs <- c(cx + ux * (half + ext) + vx * ext, cx - ux * (half + ext) + vx * ext,
              cx - ux * (half + ext) - vx * ext, cx + ux * (half + ext) - vx * ext)
      ys <- c(cy + uy * (half + ext) + vy * ext, cy - uy * (half + ext) + vy * ext,
              cy - uy * (half + ext) - vy * ext, cy + uy * (half + ext) - vy * ext)
      polygon(xs, ys, border = NA, col = col, xpd = NA)
    }
  }

  draw_all <- function() {
    par(mar = rep(0, 4), xaxs = "i", yaxs = "i")
    plot.new()
    par(usr = c(0, W_MM, H_MM, 0))            # y grows downward (mm from top)
    par(family = "Arial")

    ## column headers (bold, ink, centered per line)
    for (k in seq_len(nrow(hdr_lines))) {
      text(hdr_lines$cx_mm[k] + hdr_lines$dx_mm[k],
           hdr_lines$cy_mm[k] + hdr_lines$dy_mm[k],
           hdr_lines$text[k], adj = c(0.5, 0.5), cex = PT_HDR / 12,
           font = 2, col = INK, xpd = NA)
    }
    for (k in seq_len(nrow(lab_lines))) {
      text(lab_lines$right_mm[k] + lab_lines$dx_mm[k],
           lab_lines$cy_mm[k] + lab_lines$dy_mm[k],
           lab_lines$text[k], adj = c(1, 0.5), cex = PT_LAB / 12,
           col = unname(DB_HEX[[DB_CODE[[lab_lines$db[k]]]]]), xpd = NA)
    }
    ## dots (19 rows x 4 scales; rho==0 -> no dot)
    for (i in seq_len(19)) {
      pid <- pws[i]
      for (k in seq_along(SCALES)) {
        sc <- SCALES[k]
        rr <- disp[disp$pathway == pid & disp$scale == sc, ]
        rho <- rr$rho
        if (isTRUE(all.equal(rho, 0))) next
        col <- if (rho > 0) RED else BLU
        draw_dot(COL_X[k], row_y(i), SIZE_K * sqrt(abs(rho)), col)
      }
    }
    ## white asterisks on the two BH80-significant cells
    for (si in star_i) {
      pid <- disp$pathway[si]
      i <- which(pws == pid); k <- which(SCALES == disp$scale[si])
      draw_star(COL_X[k], row_y(i), 1.60, 0.305, "white")
    }
    ## ---------------- legend (right side) ----------------
    ## title
    text(199.573, 76.858, "dot size = |rho|", adj = c(0, 0.5),
         cex = PT_LEG / 12, col = INK, xpd = NA)
    cy_r <- c(82.840, 89.770, 96.990)
    cx_c <- 205.830
    for (j in seq_len(3)) {
      draw_ring(cx_c, cy_r[j], SIZE_K * sqrt(refs[j]), 0.102)
      text(210.150, cy_r[j], sprintf("%.2f", refs[j]), adj = c(0, 0.5),
           cex = PT_LEG / 12, col = INK, xpd = NA)
    }
    ## sign chips
    draw_dot(204.550, 106.320, 1.40, RED)
    text(208.380, 106.320, "rho > 0", adj = c(0, 0.5), cex = PT_LEG / 12,
         col = INK, xpd = NA)
    draw_dot(204.480, 113.130, 1.40, BLU)
    text(208.420, 113.130, "rho < 0", adj = c(0, 0.5), cex = PT_LEG / 12,
         col = INK, xpd = NA)
    ## star legend
    draw_star(201.270, 124.330, 1.15, 0.317, INK)
    text(204.150, 124.330, "padj:  <0.05", adj = c(0, 0.5), cex = PT_LEG / 12,
         col = INK, xpd = NA)
  }

  ## ---------------- render PNG + PDF ----------------
  png_path <- file.path(OUT, paste0(STEM, ".png"))
  pdf_path <- file.path(OUT, paste0(STEM, ".pdf"))
  if (requireNamespace("ragg", quietly = TRUE)) {
    ragg::agg_png(png_path, width = W_PX, height = H_PX, units = "px",
                  res = DPI, background = "white")
    draw_all()
    dev.off()
  } else {
    png(png_path, width = W_PX, height = H_PX, units = "px", res = DPI,
        type = "cairo", bg = "white")
    draw_all()
    dev.off()
  }
  grDevices::cairo_pdf(pdf_path, width = W_PX / DPI, height = H_PX / DPI,
                       family = "Arial")
  draw_all()
  dev.off()

  pd <- disp[, c("pathway", "pathway_rank", "scale", "scale_label", "n_pd",
                 "rho", "p_exact", "q_BH76", "q_BH80")]
  pd$row_index <- match(pd$pathway, pws)
  pd$col_index <- match(pd$scale, SCALES)
  pd$r_mm <- ifelse(pd$rho == 0, NA_real_, round(SIZE_K * sqrt(abs(pd$rho)), 3))
  pd$x_mm <- COL_X[pd$col_index]; pd$y_mm <- round(row_y(pd$row_index), 3)
  pd$fill_hex <- ifelse(pd$rho > 0, RED, ifelse(pd$rho < 0, BLU, NA))
  pd$star_bh80 <- pd$q_BH80 < 0.05
  pd$size_legend_refs <- paste(refs, collapse = "/")
  pd$size_k_mm <- SIZE_K
  pd$source <- SRC
  write.csv(pd, file.path(OUT, paste0(STEM, "_plotdata.csv")),
            row.names = FALSE, na = "")
})

## Panel G: programme and ligand-receptor scores against clinical measures (scatters)
local({
  set.seed(20261206)
  # text enlarged x1.2: point size 8.4, titles 9.84 / 11.4 pt, ticks 7.8 pt

  here <- "output/FigS10/panels"
  dir.create(here, recursive = TRUE, showWarnings = FALSE)
  DATA_D <- "data/FigS10"

  W_PX <- 4209; H_PX <- 1221; DPI <- 500
  WIN <- W_PX / DPI; HIN <- H_PX / DPI

  COL_TEXT  <- "#1A1A1A"
  COL_XLAB  <- "#454A4F"
  COL_AXES  <- "#8D96A0"
  COL_POINT <- "#BC3C29"
  COL_RIBBON <- "#DDDDE2"  # slate 8D96A0 at alpha .30 over white, solid equivalent
  MINUS <- "\u2212"
  LWD_SPINE <- 5 * 72 / DPI   # 5 px stroke at 500 dpi -> points
  LWD_LINE  <- 6 * 72 / DPI   # fit line ~6 px -> points

  yR <- function(y_px) H_PX - y_px

  read_dump <- function(p) {
    d <- read.csv(p, stringsAsFactors = FALSE, check.names = FALSE)
    pts <- d[d$part == "point", ]
    fit <- d[d$part == "fit", ]
    pts <- pts[order(pts$donor), ]
    fit <- fit[order(fit$fit_x), ]
    list(pts = pts, fit = fit)
  }
  d8  <- read_dump(file.path(DATA_D, "panelG_scatter_rank8.csv"))
  d16 <- read_dump(file.path(DATA_D, "panelG_scatter_rank16.csv"))
  ds  <- read_dump(file.path(DATA_D, "panelG_scatter_s15.csv"))

  stat_of <- function(csv_name, padj_col) {
    s <- read.csv(file.path(DATA_D, csv_name), stringsAsFactors = FALSE,
                  check.names = FALSE)
    st <- s[s$part == "panel_stats", ]
    list(rho = as.numeric(st$rho_final), p = as.numeric(st$p_final),
         padj = as.numeric(st[[padj_col]]), star = st$bh_star)
  }
  st8  <- stat_of("panelG_scatter_stats_rank8.csv",  "padj_final_bh80")
  st16 <- stat_of("panelG_scatter_stats_rank16.csv", "padj_final_bh80")
  st15 <- stat_of("panelG_scatter_stats_s15.csv",     "padj_final")
  stat_str <- function(v, p_pre, padj_pre) {
    star <- if (is.na(v$star)) "" else trimws(v$star)  # empty csv cell -> NA
    c(paste0("rho = ", MINUS, sprintf("%.3f", abs(v$rho))),
      paste0(p_pre, sprintf("%.4g", v$p)),
      paste0(padj_pre, sprintf("%.4f", v$padj),
             if (nzchar(star)) paste0(" ", star) else " ns"))
  }
  ST1 <- stat_str(st8,  "P = ",      "BH padj = ")
  ST2 <- stat_str(st16, "P = ",      "BH padj = ")
  ST3 <- stat_str(st15, "P value= ", "padj = ")

  panels <- list(
    p1 = list(
      data = d8,
      x_at = function(x) 235 + (x + 0.6) * 1771.6667,   # -0.6 @235, 0 @1298
      y_at = function(y) 400 + (80 - y) * 12.4,          # 80 @400, 30 @1020
      vspine = c(x = 235, y0 = 398, y1 = 1023),
      hspine = c(y = 1020.5, x0 = 235, x1 = 1300),
      xticks = c(`-0.6` = 235, `-0.4` = 589, `-0.2` = 943, `0` = 1298),
      xtl_base = 1096, xtick_len = 23,
      yticks = c(`80` = 400, `70` = 524, `60` = 648, `50` = 772, `40` = 896, `30` = 1020),
      ytick_len = 21, ytl_right = 195,
      title = c("Regulation of MITF M Dependent Genes",
                "Involved in Lysosome Biogenesis and",
                "Autophagy (REACTOME) score",
                "vs UPDRS-III (OFF)"),
      title_cx = 679, title_cy = c(115, 187.5, 259, 330.5), title_pt = 8.2,
      stats = ST1,
      stats_right = 1264.5, stats_cy = c(454, 519, 583), stats_left = NA,
      xlab = "gene set term score", xlab_cx = 679, xlab_cy = 1148,
      ylab = "UPDRS part III (OFF medication)", ylab_cx = 79.5, ylab_cy = 699.5
    ),
    p2 = list(
      data = d16,
      x_at = function(x) 1652 + (x + 0.4) * 2126,        # -0.4 @1652, 0.1 @2715
      y_at = function(y) 400 + (80 - y) * 12.4,
      vspine = c(x = 1652.5, y0 = 398, y1 = 1023),
      hspine = c(y = 1020.5, x0 = 1652, x1 = 2717),
      xticks = c(`-0.4` = 1652, `-0.3` = 1865, `-0.2` = 2077, `-0.1` = 2290, `0` = 2502, `0.1` = 2715),
      xtl_base = 1096, xtick_len = 23,
      yticks = c(`80` = 400, `70` = 524, `60` = 648, `50` = 772, `40` = 896, `30` = 1020),
      ytick_len = 22, ytl_right = 1612.5,
      title = c("Response to Oxidative",
                "Stress (GO BP)  score vs",
                "vs UPDRS-III (OFF)"),
      title_cx = 2104, title_cy = c(120, 205, 290), title_pt = 9.5,
      stats = ST2,
      stats_right = 2682, stats_cy = c(454, 519, 583), stats_left = NA,
      xlab = "gene set term score", xlab_cx = 2106, xlab_cy = 1148,
      ylab = "UPDRS part III (OFF medication)", ylab_cx = 1497, ylab_cy = 699.5
    ),
    p3 = list(
      data = ds,
      x_at = function(x) 3082 + (x + 5) * 53.15,         # -5 @3082, 15 @4145
      y_at = function(y) 375 + (5 - y) * 155,            # 5 @375, 1 @995
      vspine = c(x = 3082.5, y0 = 373, y1 = 997),
      hspine = c(y = 995, x0 = 3082, x1 = 4148),
      xticks = c(`-5` = 3082, `0` = 3348, `5` = 3614, `10` = 3879, `15` = 4145),
      xtl_base = 1071, xtick_len = 22,
      yticks = c(`5` = 375, `4` = 530, `3` = 685, `2` = 840, `1` = 995),
      ytick_len = 22, ytl_right = 3043,
      title = c("PCDHA10-PCDHGA1 LR", "vs Hoehn-Yahr stage"),
      title_cx = 3534, title_cy = c(134, 225), title_pt = 9.5,
      stats = ST3,
      stats_right = NA, stats_left = 3118, stats_cy = c(429, 493, 558),
      xlab = "LR product", xlab_cx = 3534.5, xlab_cy = 1147,
      ylab = "Hoehn and Yahr stage", ylab_cx = 2927, ylab_cy = 684
    )
  )

  ## ---- drawing -----------------------------------------------------------
  draw <- function() {
    par(mar = rep(0, 4), xaxs = "i", yaxs = "i", ps = 8.4, family = "Arial")
    plot.new()
    plot.window(xlim = c(0, W_PX), ylim = c(0, H_PX))

    for (nm in names(panels)) {
      p <- panels[[nm]]
      xs <- p$x_at(p$data$pts$x_plotted)
      ys <- p$y_at(p$data$pts$y_plotted)

      fx <- p$x_at(p$data$fit$fit_x)
      up <- p$y_at(p$data$fit$fit_ci95_hi)
      lo <- p$y_at(p$data$fit$fit_ci95_lo)
      polygon(c(fx, rev(fx)), c(yR(up), yR(rev(lo))),
              col = COL_RIBBON, border = NA)

      lines(fx, yR(p$y_at(p$data$fit$fit_y)), col = "#000000", lwd = LWD_LINE)

      # donor points (on top)
      r_px <- 1.4 * DPI / 25.4
      symbols(xs, yR(ys), circles = rep(r_px, length(xs)), inches = FALSE,
              add = TRUE, fg = COL_POINT, bg = COL_POINT)

      # spines
      segments(p$vspine["x"], yR(p$vspine["y0"]), p$vspine["x"], yR(p$vspine["y1"]),
               col = COL_AXES, lwd = LWD_SPINE)
      segments(p$hspine["x0"], yR(p$hspine["y"]), p$hspine["x1"], yR(p$hspine["y"]),
               col = COL_AXES, lwd = LWD_SPINE)

      for (tx in seq_along(p$xticks)) {
        x <- p$xticks[[tx]]
        segments(x, yR(p$hspine["y"] + 2.5), x, yR(p$hspine["y"] + 2.5 + p$xtick_len),
                 col = COL_AXES, lwd = LWD_SPINE)
        lab <- names(p$xticks)[tx]
        lab <- gsub("-", MINUS, lab, fixed = TRUE)
        text(x, yR(p$xtl_base - 16), labels = lab, cex = 6.5 / 7,
             col = COL_TEXT, adj = c(0.5, 0.5))
      }
      for (ty in seq_along(p$yticks)) {
        y <- p$yticks[[ty]]
        segments(p$vspine["x"] - 2.5, yR(y), p$vspine["x"] - 2.5 - p$ytick_len, yR(y),
                 col = COL_AXES, lwd = LWD_SPINE)
        text(p$ytl_right, yR(y), labels = names(p$yticks)[ty], cex = 6.5 / 7,
             col = COL_TEXT, adj = c(1, 0.5))
      }

      for (i in seq_along(p$title)) {
        text(p$title_cx, yR(p$title_cy[i]), labels = p$title[i],
             cex = p$title_pt / 7, col = COL_TEXT, font = 2, adj = c(0.5, 0.5))
      }
      # stats block
      for (i in seq_along(p$stats)) {
        if (!is.na(p$stats_right)) {
          text(p$stats_right, yR(p$stats_cy[i]), labels = p$stats[i],
               cex = 7 / 7, col = COL_TEXT, adj = c(1, 0.5))
        } else {
          text(p$stats_left, yR(p$stats_cy[i]), labels = p$stats[i],
               cex = 7 / 7, col = COL_TEXT, adj = c(0, 0.5))
        }
      }
      # axis titles
      text(p$xlab_cx, yR(p$xlab_cy), labels = p$xlab, cex = 7 / 7,
           col = COL_XLAB, adj = c(0.5, 0.5))
      text(p$ylab_cx, yR(p$ylab_cy), labels = p$ylab, cex = 7.3 / 7,
           col = COL_TEXT, adj = c(0.5, 0.5), srt = 90)
    }
  }

  png(file.path(here, "panelG_score_clinical_scatter.png"), width = W_PX, height = H_PX,
      units = "px", res = DPI, type = "cairo", bg = "white")
  draw()
  dev.off()

  cairo_pdf(file.path(here, "panelG_score_clinical_scatter.pdf"), width = WIN, height = HIN, family = "Arial")
  draw()
  dev.off()
})

## Panel H: ligand-receptor pairs against clinical measures (correlation forest)
local({
  set.seed(20261206)
  # text enlarged x1.25: header and ticks 11.25 pt, axis titles and legend 10 pt, stars 17.5 pt;
  # row labels stay at 9 pt (the longest line needs 60.1 mm of the 59.85 mm available)

  suppressPackageStartupMessages({
    library(grid)
    library(ragg)
  })

  PLOTDATA <- "data/FigS10/panelH_plotdata.csv"
  OUT_DIR  <- "output/FigS10/panels"
  dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
  STEM     <- "panelH_LR_clinical_forest"

  W_MM <- 189.1792
  H_MM <- 120.7516
  DPI  <- 500
  FONT <- "Arial"

  COL_INK   <- "#1A1A1A"
  COL_SUB   <- "#454A4F"
  COL_SPINE <- "#4D4D4D"
  COL_RULE  <- "#C8CFD6"
  COL_ZERO  <- "#8D96A0"
  COL_PD    <- "#BC3C29"
  COL_NPH   <- "#0072B5"
  MINUS <- "\u2212"
  RHO   <- "\u03c1"

  RULE_Y  <- 7.112
  X_MIN   <- 13.50
  X_MAX   <- 186.40
  ROW_T   <- 8.8876
  ROW_H   <- 6.1976
  N_ROWS  <- 15L
  SEP_YS  <- 14.9352 + (0:13) * 6.1976
  Y_AX    <- 104.4956
  TICK_DN <- 1.22

  ZERO_X0  <- 67.5386     # x of dashed zero line, column 1
  COLW     <- 20.8990     # column pitch
  XSPAN    <- 5.9944      # mm per 1.0 rho (zero -> +1 tick)
  PT_R     <- 0.889

  SCALE_HDR <- c("Duration", "HAM-A", "HAM-D", "H&Y", "MoCA", "UPDRS-III")
  HDR_X     <- c(62.84, 84.64, 105.54, 127.84, 147.21, 166.71)
  HDR_Y     <- c(2.9717, 2.9400, 2.9400, 2.9400, 2.7940, 2.9400)
  TICK_LAB_X <- c(59.54, 66.21, 71.54)      # left-justified pens, col 1
  TICK_LAB_Y   <- 107.06
  AXT_X <- 119.2276
  AXT_Y <- 112.3442
  ROW_LAB_X <- 59.85
  ROW_LAB_DY <- -0.22
  ROW1_L1_Y <- 9.50
  ROW1_L2_Y <- 12.29
  STAR_DX <- 2.635
  STAR_DY <- -1.448
  STAR_FS <- 17.5

  xm <- function(x) unit(x, "mm")
  ym <- function(y) unit(H_MM - y, "mm")
  pt2l <- function(pt) pt * 96 / 72
  zero_x <- function(j) ZERO_X0 + (j - 1L) * COLW
  fx <- function(rho, j) zero_x(j) + rho * XSPAN

  df <- read.csv(PLOTDATA, stringsAsFactors = FALSE, check.names = FALSE, encoding = "UTF-8")
  df$display_row <- as.integer(df$display_row)
  df$scale_col   <- as.integer(df$scale_col)
  df$rho         <- as.numeric(df$rho)
  df$ci95_low    <- as.numeric(df$ci95_low)
  df$ci95_high   <- as.numeric(df$ci95_high)
  df$filled_bh   <- tolower(as.character(df$filled_bh)) == "true"

  row_meta <- df[df$scale_col == 1L, ]
  row_meta <- row_meta[order(row_meta$display_row), ]

  draw_figure <- function() {
    grid.newpage()
    grid.rect(gp = gpar(fill = "white", col = NA))

    # column headers (left-aligned, bold 9pt, no dagger on MoCA)
    for (j in seq_len(6L)) {
      grid.text(SCALE_HDR[j], x = xm(HDR_X[j]), y = ym(HDR_Y[j]),
                just = c("left", "center"),
                gp = gpar(fontfamily = FONT, fontsize = 11.25, fontface = "bold", col = COL_INK))
    }

    # top header rule
    grid.segments(x0 = xm(X_MIN), y0 = ym(RULE_Y), x1 = xm(X_MAX), y1 = ym(RULE_Y),
                  gp = gpar(col = COL_RULE, lwd = pt2l(0.6), lineend = "round"))

    # vertical gridlines at rho = +/-0.5, dashed zero lines (rule -> axis)
    for (j in seq_len(6L)) {
      for (gv in c(-0.5, 0.5)) {
        grid.segments(x0 = xm(fx(gv, j)), y0 = ym(RULE_Y), x1 = xm(fx(gv, j)), y1 = ym(Y_AX),
                      gp = gpar(col = COL_RULE, lwd = pt2l(0.5), lineend = "round"))
      }
      grid.segments(x0 = xm(zero_x(j)), y0 = ym(RULE_Y), x1 = xm(zero_x(j)), y1 = ym(Y_AX),
                    gp = gpar(col = COL_ZERO, lwd = pt2l(0.7), lty = "43", lineend = "butt"))
    }

    # 14 row separators
    for (ys in SEP_YS) {
      grid.segments(x0 = xm(X_MIN), y0 = ym(ys), x1 = xm(X_MAX), y1 = ym(ys),
                    gp = gpar(col = COL_RULE, lwd = pt2l(0.4), lineend = "round"))
    }

    # bottom axis spines, downward ticks, tick labels (9pt)
    tick_vals <- c(-1.0, 0.0, 1.0)
    tick_labs <- c(paste0(MINUS, "1"), "0", "+1")
    for (j in seq_len(6L)) {
      grid.segments(x0 = xm(fx(-1, j)), y0 = ym(Y_AX), x1 = xm(fx(1, j)), y1 = ym(Y_AX),
                    gp = gpar(col = COL_SPINE, lwd = pt2l(0.75), lineend = "round"))
      for (k in seq_len(3L)) {
        grid.segments(x0 = xm(fx(tick_vals[k], j)), y0 = ym(Y_AX),
                      x1 = xm(fx(tick_vals[k], j)), y1 = ym(Y_AX + TICK_DN),
                      gp = gpar(col = COL_SPINE, lwd = pt2l(0.75), lineend = "round"))
        grid.text(tick_labs[k], x = xm(TICK_LAB_X[k] + (j - 1L) * COLW), y = ym(TICK_LAB_Y),
                  just = c("left", "center"),
                  gp = gpar(fontfamily = FONT, fontsize = 11.25, col = COL_SUB))
      }
    }

    # bottom axis title (bold 8pt, centered)
    grid.text(paste0("Spearman ", RHO, " (95% CI)"),
              x = xm(AXT_X), y = ym(AXT_Y), just = c("center", "center"),
              gp = gpar(fontfamily = FONT, fontsize = 10.0, fontface = "bold", col = COL_INK))

    # row labels (right-justified 9pt; row 1 is two lines)
    for (i in seq_len(N_ROWS)) {
      yc <- ROW_T + (i - 1L) * ROW_H + ROW_H / 2.0
      lab <- row_meta$row_label_lines[i]
      if (grepl(" / ", lab, fixed = TRUE)) {
        parts <- strsplit(lab, " / ", fixed = TRUE)[[1]]
        grid.text(parts[1], x = xm(ROW_LAB_X), y = ym(ROW1_L1_Y),
                  just = c("right", "center"),
                  gp = gpar(fontfamily = FONT, fontsize = 9.0, col = COL_INK))
        grid.text(parts[2], x = xm(ROW_LAB_X), y = ym(ROW1_L2_Y),
                  just = c("right", "center"),
                  gp = gpar(fontfamily = FONT, fontsize = 9.0, col = COL_INK))
      } else {
        grid.text(lab, x = xm(ROW_LAB_X), y = ym(yc + ROW_LAB_DY),
                  just = c("right", "center"),
                  gp = gpar(fontfamily = FONT, fontsize = 9.0, col = COL_INK))
      }
    }

    # 90 CI bars + points
    ci_x0 <- fx(df$ci95_low,  df$scale_col)
    ci_x1 <- fx(df$ci95_high, df$scale_col)
    pt_x  <- fx(df$rho,       df$scale_col)
    pt_y  <- ROW_T + (df$display_row - 1L) * ROW_H + ROW_H / 2.0
    grid.segments(x0 = xm(ci_x0), y0 = ym(pt_y), x1 = xm(ci_x1), y1 = ym(pt_y),
                  gp = gpar(col = COL_INK, lwd = pt2l(1.0), lineend = "round"))
    edge_col <- ifelse(df$rho > 0, COL_PD, COL_NPH)
    fill_col <- ifelse(df$filled_bh, edge_col, "white")
    grid.circle(x = xm(pt_x), y = ym(pt_y), r = unit(PT_R, "mm"),
                gp = gpar(fill = fill_col, col = edge_col, lwd = pt2l(0.9)))

    # grid-BH star (face only)
    bh_idx <- which(nzchar(trimws(df$star_bh)))
    for (idx in bh_idx) {
      grid.text(df$star_bh[idx],
                x = xm(pt_x[idx] + STAR_DX), y = ym(pt_y[idx] + STAR_DY),
                just = c("left", "center"),
                gp = gpar(fontfamily = FONT, fontsize = STAR_FS, col = COL_INK))
    }

    # legend, 3 lines, 8pt
    y_c1 <- 107.645
    grid.circle(x = xm(9.398), y = ym(y_c1), r = unit(PT_R, "mm"),
                gp = gpar(fill = "white", col = COL_PD, lwd = pt2l(0.9)))
    grid.circle(x = xm(13.818), y = ym(y_c1), r = unit(PT_R, "mm"),
                gp = gpar(fill = "white", col = COL_NPH, lwd = pt2l(0.9)))
    grid.text("hollow = n.s. (grid BH)", x = xm(15.35), y = ym(107.696),
              just = c("left", "center"),
              gp = gpar(fontfamily = FONT, fontsize = 10.0, col = COL_SUB))
    grid.text(paste0("red = ", RHO, " > 0, blue = ", RHO, " < 0"),
              x = xm(15.41), y = ym(111.303), just = c("left", "center"),
              gp = gpar(fontfamily = FONT, fontsize = 10.0, col = COL_SUB))
    grid.text("* padj < 0.05", x = xm(13.44), y = ym(114.910),
              just = c("left", "center"),
              gp = gpar(fontfamily = FONT, fontsize = 10.0, col = COL_SUB))
  }

  png_path <- file.path(OUT_DIR, paste0(STEM, ".png"))
  pdf_path <- file.path(OUT_DIR, paste0(STEM, ".pdf"))

  ragg::agg_png(png_path, width = W_MM, height = H_MM, units = "mm", res = DPI, background = "white")
  draw_figure()
  invisible(dev.off())

  grDevices::cairo_pdf(pdf_path, width = W_MM / 25.4, height = H_MM / 25.4, bg = "white")
  draw_figure()
  invisible(dev.off())
})

## The eight panels assembled into one figure
local({
  set.seed(20261206)

  suppressPackageStartupMessages({
    library(grid)
    library(png)
    library(ragg)
  })

  ROOT <- "."
  OUTP <- "output/FigS10/panels"
  STEM <- "FigS10_board"

  W_PT <- 4594.02978515625
  H_PT <- 5728.9501953125
  S <- 0.5
  PT2MM <- 25.4 / 72
  W_MM <- W_PT * PT2MM * S          # 810.3358
  H_MM <- H_PT * PT2MM * S          # 1010.4200
  DPI <- 300

  FS_LETTER <- 1.25                 # panel letters 60 -> 75 pt

  panels <- list(
    list(tag = "A",     png = file.path(OUTP, "panelA_TF_volcano.png"),
         bbox = c(76.0, 29.3, 2002.4, 1502.0)),
    list(tag = "B",     png = file.path(OUTP, "panelB_TF_pathway.png"),
         bbox = c(2067.9, 45.6, 4342.5, 943.0)),
    list(tag = "C",     png = file.path(OUTP, "panelC_LR_heatmap_500dpi.png"),
         bbox = c(-3.8, 1832.7, 1693.8, 3417.6)),
    list(tag = "Drecv", png = file.path(OUTP, "panelD_chord_recv.png"),
         bbox = c(1684.7, 936.2, 3122.0, 2753.0)),
    list(tag = "Dsend", png = file.path(OUTP, "panelD_chord_send.png"),
         bbox = c(3134.3, 936.6, 4569.0, 2752.6)),
    list(tag = "E",     png = file.path(OUTP, "panelE_LR_pair_boxplots.png"),
         bbox = c(1866.4, 2817.4, 4440.7, 3519.8)),
    list(tag = "F",     png = file.path("output", "FigS10", "panelF_pathway_clinical_dotgrid.png"),
         bbox = c(43.3, 3600.4, 2247.0, 5597.4)),
    list(tag = "G",     png = file.path("output", "FigS10", "panels", "panelG_score_clinical_scatter.png"),
         bbox = c(2397.7, 3613.9, 4578.1, 4246.4)),
    list(tag = "H",     png = file.path(OUTP, "panelH_LR_clinical_forest.png"),
         bbox = c(2371.0, 4320.4, 4504.4, 5682.2))
  )

  letters <- list(
    list(t = "A", cx = (44.2 + 87.5) / 2,   cy = (23.5 + 104.3) / 2),
    list(t = "B", cx = (2000.3 + 2040.3) / 2, cy = (23.5 + 104.3) / 2),
    list(t = "C", cx = (62.6 + 102.6) / 2,  cy = (1477.6 + 1558.4) / 2),
    list(t = "D", cx = (1719.2 + 1762.5) / 2, cy = (1185.9 + 1266.7) / 2),
    list(t = "E", cx = (1722.2 + 1758.8) / 2, cy = (2752.6 + 2833.4) / 2),
    list(t = "F", cx = (62.9 + 96.3) / 2,   cy = (3534.5 + 3615.3) / 2),
    list(t = "G", cx = (2398.3 + 2441.6) / 2, cy = (3534.5 + 3615.3) / 2),
    list(t = "H", cx = (2398.3 + 2441.6) / 2, cy = (4334.6 + 4415.5) / 2)
  )

  rasters <- lapply(panels, function(p) readPNG(p$png))

  draw_board <- function() {
    grid.newpage()
    grid.rect(0, 0, unit(1, "npc"), unit(1, "npc"), gp = gpar(fill = "white", col = NA))
    for (k in seq_along(panels)) {
      p <- panels[[k]]
      x0 <- p$bbox[1] * PT2MM * S
      y0 <- p$bbox[2] * PT2MM * S
      w  <- (p$bbox[3] - p$bbox[1]) * PT2MM * S
      h  <- (p$bbox[4] - p$bbox[2]) * PT2MM * S
      grid.raster(rasters[[k]],
                  x = unit(x0, "mm"), y = unit(H_MM - y0, "mm"),
                  width = unit(w, "mm"), height = unit(h, "mm"),
                  just = c("left", "top"), interpolate = TRUE)
    }
    for (l in letters) {
      grid.text(l$t,
                x = unit(l$cx * PT2MM * S, "mm"),
                y = unit(H_MM - l$cy * PT2MM * S, "mm"),
                just = "centre",
                gp = gpar(fontfamily = "Times New Roman",
                          fontsize = 60 * FS_LETTER, col = "black"))
    }
  }

  dir.create(file.path(ROOT, "out"), recursive = TRUE, showWarnings = FALSE)
  png_path <- file.path("output", "FigS10", paste0(STEM, ".png"))
  pdf_path <- file.path("output", "FigS10", paste0(STEM, ".pdf"))

  agg_png(png_path, width = W_MM, height = H_MM, units = "mm", res = DPI,
          background = "white")
  draw_board()
  invisible(dev.off())

  cairo_pdf(pdf_path, width = W_MM / 25.4, height = H_MM / 25.4, bg = "white")
  draw_board()
  invisible(dev.off())

})
