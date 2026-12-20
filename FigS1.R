# Figure S1. Quality control of the 18 libraries before and after filtering.
#
# Inputs : data/FigS1/  (result tables of the analysis steps in analysis/)
# Outputs: output/FigS1/  (PNG and PDF of each panel, plus the plotted values as CSV)
# Run    : from the package root,  Rscript --vanilla FigS1.R

set.seed(20261206)

# work from the package root whatever the calling directory
invisible(local({
  f <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  setwd(if (length(f)) dirname(normalizePath(sub("^--file=", "", f[1]), winslash = "/")) else getwd())
}))

## Shared drawing helpers (mm canvas, origin top-left)
suppressPackageStartupMessages({
  library(grid)
})

set.seed(20261206)

## ---- font resolution -------------------------------------------------------
## On Windows, cairo finds Arial through fontconfig only when it is pointed at the
## system font directory; a minimal fonts.conf is written to the session temp dir.
if (.Platform$OS.type == "windows") {
  FCFG_DIR <- file.path(tempdir(), "fontconfig")
  dir.create(FCFG_DIR, recursive = TRUE, showWarnings = FALSE)
  writeLines(c('<?xml version="1.0"?>',
               '<!DOCTYPE fontconfig SYSTEM "urn:fontconfig:fonts.dtd">',
               '<fontconfig>',
               sprintf('  <dir>%s</dir>', file.path(Sys.getenv("WINDIR"), "Fonts")),
               sprintf('  <cachedir>%s</cachedir>',
                       gsub("\\\\", "/", file.path(Sys.getenv("TEMP"), "fc-cache"))),
               '</fontconfig>'),
            file.path(FCFG_DIR, "fonts.conf"))
  Sys.setenv(FONTCONFIG_PATH = FCFG_DIR)
}
FONT_FAMILY <- "Arial"

PT2MM <- 25.4 / 72.0
DPI   <- 300
## cairo devices take lwd in points directly (physical stroke = lwd pt at any res);
LW    <- function(pt) pt

INK <- "#1A1A1A"

## ---- text enlargement ----
FS_MULT <- 1.25
FS_MIN  <- 7.0    # ...and never below 7 pt at final (natural page) size
fs_adj  <- function(fs) max(fs * FS_MULT, FS_MIN)

## text sizes: mapped values are already the final print size; everything else goes through fs_adj().
rescale_fs <- function(anchors, map = NULL) {
  for (i in seq_along(anchors$texts)) {
    t <- anchors$texts[[i]]
    k <- as.character(round(t$fs, 2))
    if (!is.null(map) && !is.null(map[[k]])) t$fs_final <- map[[k]]
    anchors$texts[[i]] <- t
  }
  anchors
}

render_page_pt <- function(stem, w_pt, h_pt, panels, dpi = DPI) {
  ## panels: list of list(ox, oy, w, h, draw) -- page origins in pt, y down from page top.
  ## absolute viewport positioning uses INCHES (= pt/72); grid's "pt" unit is
  ## 1/72.27 in (TeX big points) and would shrink all positions by 0.37% toward the
  dir.create(dirname(stem), recursive = TRUE, showWarnings = FALSE)
  w_mm <- w_pt * PT2MM; h_mm <- h_pt * PT2MM
  for (dev in c("png", "pdf")) {
    if (dev == "png") {
      grDevices::png(paste0(stem, ".png"), width = w_mm, height = h_mm,
                     units = "mm", res = dpi, bg = "white", type = "cairo",
                     family = FONT_FAMILY)
    } else {
      grDevices::cairo_pdf(paste0(stem, ".pdf"), width = w_pt / 72.0, height = h_pt / 72.0,
                           family = FONT_FAMILY, bg = "white", onefile = TRUE)
    }
    grid.newpage()
    pushViewport(viewport(x = 0.5, y = 0.5, width = unit(w_mm, "mm"), height = unit(h_mm, "mm"),
                          xscale = c(0, w_pt), yscale = c(h_pt, 0)))
    for (p in panels) {
      pushViewport(viewport(x = unit(p$ox / 72.0, "inches"),
                            y = unit((h_pt - p$oy - p$h) / 72.0, "inches"),
                            width = unit(p$w / 72.0, "inches"),
                            height = unit(p$h / 72.0, "inches"),
                            just = c("left", "bottom"),
                            xscale = c(0, p$w), yscale = c(p$h, 0), clip = "off"))
      p$draw()
      popViewport()
    }
    popViewport()
    grDevices::dev.off()
  }
  invisible(stem)
}

seg <- function(x0, y0, x1, y1, col, lw_pt, lty = 1) {
  grid.segments(x0, y0, x1, y1, default.units = "native",
                gp = gpar(col = col, lwd = LW(lw_pt), lty = lty, lineend = "butt"))
}

rect_pt <- function(x0, y0, w, h, fill = NA, col = NA, lw_pt = 0.5, alpha = 1) {
  grid.rect(x = x0, y = y0, width = w, height = h, just = c("left", "top"),
            default.units = "native",
            gp = gpar(fill = fill, col = col, lwd = LW(lw_pt), alpha = alpha))
}

circle_pt <- function(x, y, r_pt, fill, col, lw_pt) {
  grid.circle(x = x, y = y, r = unit(r_pt / 72.0, "inches"), default.units = "native",
              gp = gpar(fill = fill, col = col, lwd = LW(lw_pt)))
}

poly_pt <- function(x, y, fill, col, lw_pt, alpha = 1) {
  grid.polygon(x = x, y = y, default.units = "native",
               gp = gpar(fill = fill, col = col, lwd = LW(lw_pt), alpha = alpha))
}

line_pt <- function(x, y, col, lw_pt, alpha = 1) {
  grid.lines(x = x, y = y, default.units = "native",
             gp = gpar(col = col, lwd = LW(lw_pt), alpha = alpha, lineend = "butt",
                       linejoin = "round"))
}

## dashed line drawn as explicit segments (dash pt on / gap pt off) -- exact phase
dashed_seg <- function(x0, y0, x1, y1, col, lw_pt, on = 2.592, off = 1.555) {
  L <- sqrt((x1 - x0)^2 + (y1 - y0)^2)
  if (L <= 0) return(invisible())
  ux <- (x1 - x0) / L; uy <- (y1 - y0) / L
  period <- on + off
  n <- floor((L + off) / period)
  for (k in seq_len(n)) {
    s0 <- (k - 1) * period
    s1 <- min(s0 + on, L)
    if (s1 <= s0) break
    seg(x0 + ux * s0, y0 + uy * s0, x0 + ux * s1, y0 + uy * s1, col, lw_pt)
  }
}

## fs scaled by fs_adj(); positions may be pre-nudged via adjust_anchors().
draw_texts <- function(anchors) {
  for (t in anchors$texts) {
    fp <- switch(t$face, "bold" = 2, "italic" = 3, 1)
    fs <- if (!is.null(t$fs_final)) t$fs_final else fs_adj(t$fs)
    grid.text(t$t, x = unit(t$cx, "native"), y = unit(t$cy, "native"),
              just = c("centre", "centre"), rot = if (isTRUE(t$rot)) 90 else 0,
              gp = gpar(col = paste0("#", t$col), fontsize = fs, fontface = fp,
                        fontfamily = FONT_FAMILY))
  }
}

## nudge selected text positions (matched by text and position)
adjust_anchors <- function(anchors, adj) {
  for (a in adj) {
    hit <- FALSE
    for (i in seq_along(anchors$texts)) {
      t <- anchors$texts[[i]]
      if (identical(t$t, a$t) && abs(t$cx - a$cx) < 0.5 && abs(t$cy - a$cy) < 0.5) {
        if (!is.null(a$cx_new)) t$cx <- a$cx_new
        if (!is.null(a$cy_new)) t$cy <- a$cy_new
        anchors$texts[[i]] <- t
        hit <- TRUE
      }
    }
    if (!hit) warning(sprintf("anchor nudge not applied: %s @ (%.2f, %.2f)", a$t, a$cx, a$cy))
  }
  anchors
}

read_anchors <- function(path) {
  x <- readRDS(path)
  if (!is.null(x$texts) && is.data.frame(x$texts))
    x$texts <- lapply(seq_len(nrow(x$texts)),
                      function(i) as.list(x$texts[i, , drop = FALSE]))
  x
}

bw_fun <- function(v, mult = 1.25) {
  n <- length(v)
  mu <- mean(v)
  sd_pop <- sqrt(mean((v - mu)^2))
  q <- stats::quantile(v, c(0.25, 0.75), names = FALSE, type = 7)
  iqr <- q[2] - q[1]
  sig <- if (iqr > 0) min(sd_pop, iqr / 1.349) else sd_pop
  base <- if (sig > 0) sig else sd_pop
  max(1.06 * base * n^(-0.2) * mult, 0.025)
}

violin_poly <- function(vals, x, half, ylim) {
  v <- vals
  n <- length(v)
  bw <- bw_fun(v)
  p <- stats::quantile(v, c(0.005, 0.995), names = FALSE, type = 7)
  ylo <- max(ylim[1], p[1] - bw)
  yhi <- min(ylim[2], p[2] + bw)
  g <- seq(ylo, yhi, length.out = 90)
  d <- vapply(g, function(gg) sum(exp(-0.5 * ((gg - v) / bw)^2)), 0.0)
  d <- d / max(d) * half
  list(x = c(x - d, rev(x + d)), y = c(g, rev(g)))
}

## Quality-control board: A pre-filtering violins, B mitochondrial fraction density, C per-sample severity ranking, D post-filtering violins
local({

  set.seed(20261206)

  ORDER <- c(sprintf("PD%d", 1:11), sprintf("NPH%d", 1:7))   # 18 libraries in display order
  is_nph7 <- ORDER == "NPH7"
  grp_pd <- !is_nph7 & startsWith(ORDER, "PD")
  C_PD <- "#BC3C29"; C_NPH <- "#0072B5"; C_EXC <- "#BFBFBF"; EDGE <- "#404040"
  fill_col <- ifelse(grp_pd, C_PD, ifelse(is_nph7, C_EXC, C_NPH))

  pc <- utils::read.csv(gzfile(file.path("data", "FigS1", "qc_per_cell_metrics_18samples.csv.gz")),
                        stringsAsFactors = FALSE)
  pc$label <- pc$sample

  ## ============================ panel A ============================
  ## per-sample cell values (log10, floored at 0.05)
  cells <- lapply(ORDER, function(s) {
    sub <- pc[pc$label == s, ]
    list(gene = log10(pmax(sub$nFeature, 0.05)),
         count = log10(pmax(sub$nCount, 0.05)),
         mt = log10(pmax(sub$pct_mt, 0.05)),
         mt_raw = sub$pct_mt)
  })
  names(cells) <- ORDER

  mt_p90 <- vapply(ORDER, function(s) stats::quantile(cells[[s]]$mt_raw, 0.9,
                                                      names = FALSE, type = 7), 0.0)

  AX_L_A <- 28.83; AX_R_A <- 523.92
  ROW_TOP_A <- c(17.22, 68.30, 119.37); ROW_H_A <- 46.29
  XLIM_A <- c(-0.62, 17.62)
  XPITCH_A <- (AX_R_A - AX_L_A) / (XLIM_A[2] - XLIM_A[1])
  xc_A <- function(u) AX_L_A + (u - XLIM_A[1]) * XPITCH_A
  LIMS_A <- list(c(1.90, 4.45), c(2.25, 5.50), c(log10(0.02), 2.65))
  YTK_A <- list(c(2, 3, 4), c(3, 4), c(log10(0.05), 0, 1, 2))
  THR_A <- list(c(800, 6000), c(500), c(3))
  KEY_A <- c("gene", "count", "mt")
  HALF_PT_A <- 0.38 * XPITCH_A
  yr_A <- function(row, v) ROW_TOP_A[row] + (LIMS_A[[row]][2] - v) / diff(LIMS_A[[row]]) * ROW_H_A

  anchors_A <- adjust_anchors(rescale_fs(read_anchors(file.path("data", "FigS1", "FigS1_A_layout.Rds")),
                                         map = list("8" = 9.0)),
    list(list(t = "excluded", cx = 507.08, cy = 177.01, cy_new = 178.60),
         ## "10,000" at 9 pt Arial (half-width 13.76) would start 0.33 pt off the page
         ## the right edge stays clear of the spine at 28.83 pt
         list(t = "10,000", cx = 13.43, cy = 24.72, cx_new = 14.60),
         list(t = "10,000", cx = 13.43, cy = 88.99, cx_new = 14.60)))

  draw_A <- function() {
    ## NPH7 exclusion band (9E9E9E @ 6%), behind everything
    for (r in 1:3) rect_pt(494.87, ROW_TOP_A[r], 519.3 - 494.87, ROW_H_A,
                           fill = "#9E9E9E", alpha = 0.06)
    ## violins + median dots + mt p90 caps
    for (r in 1:3) {
      k <- KEY_A[r]; lim <- LIMS_A[[r]]
      for (i in seq_along(ORDER)) {
        pl <- violin_poly(cells[[i]][[k]], xc_A(i - 1), HALF_PT_A, lim)
        poly_pt(pl$x, yr_A(r, pl$y), fill_col[i], EDGE, 0.417)
        circle_pt(xc_A(i - 1), yr_A(r, stats::median(cells[[i]][[k]])), 1.11,
                  "white", EDGE, 0.463)
        if (r == 3) {
          y90 <- yr_A(3, log10(max(mt_p90[i], 0.05)))
          seg(xc_A(i - 1) - 0.16 * XPITCH_A, y90, xc_A(i - 1) + 0.16 * XPITCH_A, y90, EDGE, 1.018)
        }
      }
      ## dashed thresholds
      for (tv in THR_A[[r]]) dashed_seg(AX_L_A, yr_A(r, log10(tv)), AX_R_A, yr_A(r, log10(tv)),
                                        "#8A8A8A", 0.648)
    }
    circle_pt(308.55, 123.08, 1.11, "white", EDGE, 0.463)
    seg(361.53, 123.08, 370.44, 123.08, EDGE, 1.018)
    ## spines
    for (r in 1:3) seg(AX_L_A, ROW_TOP_A[r], AX_L_A, ROW_TOP_A[r] + ROW_H_A, INK, 0.555)
    seg(AX_L_A, ROW_TOP_A[3] + ROW_H_A, AX_R_A, ROW_TOP_A[3] + ROW_H_A, INK, 0.555)
    ## y ticks per row
    for (r in 1:3) for (tk in YTK_A[[r]]) seg(AX_L_A - 1.85, yr_A(r, tk), AX_L_A, yr_A(r, tk), INK, 0.555)
    ## x ticks under the mt row
    for (i in seq_along(ORDER)) seg(xc_A(i - 1), ROW_TOP_A[3] + ROW_H_A,
                                    xc_A(i - 1), ROW_TOP_A[3] + ROW_H_A + 1.85, INK, 0.555)
    draw_texts(anchors_A)
  }

  ## ============================ panel B ============================
  MT_FLOOR <- 0.05
  SQ2PI <- sqrt(2 * pi)
  vals <- lapply(ORDER, function(s) log10(pmax(pc$pct_mt[pc$label == s], MT_FLOOR)))
  names(vals) <- ORDER

  MT_MAX <- max(pc$pct_mt)
  C_LO <- log10(0.02)
  C_HI <- log10(max(100.0, MT_MAX * 1.05))
  NGRID <- 340L
  grid_kde <- seq(C_LO, C_HI, length.out = NGRID)

  kde_curve <- function(v) {
    bw <- bw_fun(v, 1.25)
    dens <- vapply(grid_kde, function(g) sum(exp(-0.5 * ((g - v) / bw)^2)), 0.0)
    dens / (length(v) * bw * SQ2PI)
  }
  DENS <- lapply(vals, kde_curve)
  RET <- ORDER[ORDER != "NPH7"]
  RET_ENV <- pmax(do.call(pmax, DENS[RET]), 0.01)

  ## last mitochondrial-fraction value at which a retained sample lies above the NPH7 density
  above <- lapply(RET, function(s) {
    m <- (DENS[[s]] > DENS[["NPH7"]]) & (grid_kde >= log10(3.0))
    if (any(m)) c(min(grid_kde[m]), max(grid_kde[m])) else NULL
  })
  last_above <- max(vapply(Filter(Negate(is.null), above), function(z) z[2], 0.0))

  AX_L_B <- 34.14; AX_R_B <- 254.16; AX_T_B <- 16.99; AX_B_B <- 176.78
  XDEC <- (AX_R_B - AX_L_B) / (C_HI - C_LO)
  YDEC <- 46.44
  x_pt_B <- function(lv) AX_L_B + (lv - C_LO) * XDEC
  y_pt_B <- function(d) AX_B_B - log10(pmax(d, 0.01) / 0.01) * YDEC

  anchors_B <- rescale_fs(read_anchors(file.path("data", "FigS1", "FigS1_B_layout.Rds")),
                          map = list("8" = 9.0))

  draw_B <- function() {
    for (s in RET) line_pt(x_pt_B(grid_kde), y_pt_B(DENS[[s]]), "#C6C6C6", 0.509)
    m <- (grid_kde >= last_above) & (DENS[["NPH7"]] > RET_ENV)
    rle <- rle(m)
    end <- cumsum(rle$lengths); beg <- end - rle$lengths + 1L
    for (j in which(rle$values)) {
      idx <- beg[j]:end[j]
      poly_pt(c(x_pt_B(grid_kde[idx]), rev(x_pt_B(grid_kde[idx]))),
              c(y_pt_B(DENS[["NPH7"]][idx]), rev(y_pt_B(RET_ENV[idx]))),
              fill = "#4A4A4A", col = NA, lw_pt = 0.1, alpha = 0.10)
    }
    line_pt(x_pt_B(grid_kde), y_pt_B(DENS[["NPH7"]]), "#4A4A4A", 1.481)
    ## dashed 3/5/10% vlines
    for (lv in log10(c(3, 5, 10))) dashed_seg(x_pt_B(lv), AX_T_B, x_pt_B(lv), AX_B_B, "#9A9A9A", 0.648)
    ## spines
    seg(AX_L_B, AX_T_B, AX_L_B, AX_B_B, INK, 0.555)
    seg(AX_L_B, AX_B_B, AX_R_B, AX_B_B, INK, 0.555)
    ## y ticks: majors + minors
    majy <- c(0.01, 0.1, 1, 10)
    for (v in majy) seg(AX_L_B - 1.85, y_pt_B(v), AX_L_B, y_pt_B(v), INK, 0.555)
    minors <- c(outer(c(2:9), c(-2, -1, 0, 1), function(m, e) m * 10^e))
    minors <- minors[minors >= 0.02 & minors <= 10^(log10(0.01) + (AX_B_B - AX_T_B) / YDEC) & minors < 10]
    minors <- minors[!minors %in% c(0.01, 0.1, 1, 10)]
    for (v in minors) seg(AX_L_B - 1.85, y_pt_B(v), AX_L_B, y_pt_B(v), INK, 0.555)
    ## x ticks
    for (v in c(0.05, 0.1, 1, 10, 100)) seg(x_pt_B(log10(v)), AX_B_B, x_pt_B(log10(v)), AX_B_B + 1.85, INK, 0.555)
    draw_texts(anchors_B)
  }

  ## ============================ panel C ============================
  PD_CSV <- file.path("data", "FigS1", "FigS1_sample_severity_plotdata.csv")
  rows <- utils::read.csv(PD_CSV, stringsAsFactors = FALSE, check.names = FALSE)
  donors <- rows$donor
  grp <- setNames(rows$group, donors)
  oth <- which(donors != "NPH7")
  score_cols <- c("score_captured", "score_mt_p90", "score_lt500", "score_dip", "score_post_qc")
  sev <- t(as.matrix(rows[, score_cols]))          # 5 x 18
  COL_X <- c(0.0, 1.30, 2.55, 4.00, 5.15)

  AX_L_C <- 34.2; AX_R_C <- 252.61; AX_T_C <- 5.67; AX_B_C <- 165.47
  Y0 <- 156.93
  YU <- 121.98
  XU <- 34.179
  x_pt_C <- function(u) AX_L_C + (u + 0.62) * XU
  y_pt_C <- function(v) Y0 - v * YU

  STEP <- 0.11662; R_CHK <- 1.79305; R_7CHK <- 2.45; GAP <- 0.4
  dodge_column <- function(c) {
    placed <- list(c(y = 1.0, x = 0.0, r = R_7CHK))
    out <- numeric(0)
    ord <- order(sev[c, oth], method = "radix")    # stable
    for (k in ord) {
      i <- oth[k]
      y <- unname(sev[c, i])
      dx <- NA
      for (m in 0:60) {
        cands <- if (m == 0) 0.0 else c(m * STEP, -m * STEP)
        ok <- cands[vapply(cands, function(d) {
          clear <- all(vapply(placed, function(p)
            sqrt(((d - p[["x"]]) * XU)^2 + ((y - p[["y"]]) * YU)^2) >=
              p[["r"]] + R_CHK + GAP, TRUE))
          tag_hit <- (d + R_CHK / XU > -0.19 && d - R_CHK / XU < 0.19 &&
                        y + R_CHK / YU > 1.048 && y - R_CHK / YU < 1.135)
          clear && !tag_hit
        }, TRUE)]
        if (length(ok) > 0) { dx <- unname(ok[1]); break }
      }
      if (is.na(dx)) stop("dodge failed in column ", c)
      out[[as.character(i)]] <- dx
      placed <- append(placed, list(c(y = y, x = dx, r = R_CHK)))
    }
    out
  }
  dodges <- lapply(seq_along(COL_X), dodge_column)

  anchors_C <- rescale_fs(read_anchors(file.path("data", "FigS1", "FigS1_C_layout.Rds")),
                          map = list("8" = 9.0))

  draw_C <- function() {
    ## gridlines y=0 / y=1
    seg(AX_L_C, Y0, AX_R_C, Y0, "#E3E3E3", 0.463)
    seg(AX_L_C, Y0 - YU, AX_R_C, Y0 - YU, "#E3E3E3", 0.463)
    ## NPH7 open circles at 1
    for (c in seq_along(COL_X))
      circle_pt(x_pt_C(COL_X[c]), y_pt_C(1), 2.0, "white", "#5A5A5A", 0.833)
    ## severity dots (dodged)
    for (c in seq_along(COL_X)) {
      dg <- dodges[[c]]
      for (k in seq_along(oth)) {
        i <- oth[k]
        fill <- if (grp[[donors[i]]] == "PD") C_PD else C_NPH
        circle_pt(x_pt_C(COL_X[c] + dg[[as.character(i)]]), y_pt_C(sev[c, i]),
                  1.803, fill, "#6E6E6E", 0.278)
      }
    }
    ## keeps >=2.2 pt gaps, no shift needed in C)
    circle_pt(179.91, 190.83, 1.803, C_PD, "#6E6E6E", 0.278)
    circle_pt(203.30, 190.83, 1.803, C_NPH, "#6E6E6E", 0.278)
    circle_pt(231.36, 190.83, 2.0, "white", "#5A5A5A", 0.833)
    ## spines
    seg(AX_L_C, AX_T_C, AX_L_C, AX_B_C, INK, 0.555)
    seg(AX_L_C, AX_B_C, AX_R_C, AX_B_C, INK, 0.555)
    draw_texts(anchors_C)
  }

  ## ============================ panel D ============================
  pd <- utils::read.csv(file.path("data", "FigS1", "FigS1_QC_violins_plotdata.csv"),
                        colClasses = c("character", "NULL", "character", "NULL", "NULL", "numeric"),
                        stringsAsFactors = FALSE)
  SAMPLE_ORDER <- c(paste0("PD", 1:11), paste0("NPH", 1:6))
  MLABS <- c("Genes / nucleus (log10)", "UMI / nucleus (log10)", "Mitochondrial % (log10)")

  AX_L_D <- 31.1; AX_R_D <- 539.85
  ROW_TOP_D <- c(406.56, 478.17, 549.77) - 377.0
  ROW_H_D <- c(52.88, 52.88, 69.81)
  XPITCH_D <- 29.51
  xc_D <- function(u) 49.39 + XPITCH_D * u
  LIM_MEAS <- list(c(2.5077, 3.8958), c(2.5141, 4.7614), c(-1.4608, 0.8977))
  YTK_D <- list(c(log10(3000), log10(1000)), c(log10(30000), log10(10000), log10(3000), log10(1000)),
                c(log10(3), 0, log10(0.3), log10(0.1), log10(0.05)))
  yr_D <- function(row, v) ROW_TOP_D[row] + (LIM_MEAS[[row]][2] - v) / diff(LIM_MEAS[[row]]) * ROW_H_D[row]

  C_PDD <- "#BC3C29"; C_NPHD <- "#0072B5"; EDGE_D <- "#404040"

  panels_data <- vector("list", 3L)
  for (idx in 1:3) {
    m <- MLABS[idx]
    sub <- pd[pd$metric == m, ]
    sp_list <- split(sub$log10_plotted, sub$donor_lab)
    polys <- vector("list", length(SAMPLE_ORDER))
    meds <- numeric(length(SAMPLE_ORDER))
    for (i in seq_along(SAMPLE_ORDER)) {
      d <- SAMPLE_ORDER[i]
      v <- sp_list[[d]]
      polys[[i]] <- violin_poly(v, xc_D(i - 1), 0.38 * XPITCH_D, LIM_MEAS[[idx]])
      meds[i] <- stats::median(v)
    }
    panels_data[[idx]] <- list(polys = polys, meds = meds)
  }

  anchors_D <- adjust_anchors(read_anchors(file.path("data", "FigS1", "FigS1_D_layout.Rds")),
    list(list(t = "PD (n = 11)", cx = 465.48, cy = 14.57, cx_new = 462.00),
         list(t = "NPH (n = 6)", cx = 523.13, cy = 14.57, cx_new = 523.45)))

  draw_D <- function() {
    ## violins + median dots
    for (idx in 1:3) {
      pdt <- panels_data[[idx]]
      for (i in seq_along(SAMPLE_ORDER)) {
        pl <- pdt$polys[[i]]
        ci <- if (startsWith(SAMPLE_ORDER[i], "PD")) C_PDD else C_NPHD
        poly_pt(pl$x, yr_D(idx, pl$y), ci, EDGE_D, 0.325)
        circle_pt(xc_D(i - 1), yr_D(idx, pdt$meds[i]), 1.155, "white", "#3A3A3A", 0.433)
      }
      seg(AX_L_D, ROW_TOP_D[idx], AX_L_D, ROW_TOP_D[idx] + ROW_H_D[idx], INK, 0.542)
      if (idx == 3L) seg(AX_L_D, ROW_TOP_D[3] + ROW_H_D[3], AX_R_D, ROW_TOP_D[3] + ROW_H_D[3], INK, 0.542)
      for (tk in YTK_D[[idx]]) seg(AX_L_D - 2.03, yr_D(idx, tk), AX_L_D, yr_D(idx, tk), INK, 0.542)
    }
    ## x tick marks under the mt row
    for (i in seq_along(SAMPLE_ORDER))
      seg(xc_D(i - 1), ROW_TOP_D[3] + ROW_H_D[3], xc_D(i - 1), ROW_TOP_D[3] + ROW_H_D[3] + 1.88, INK, 0.542)
    ## legend keys (PD and NPH donors)
    rect_pt(428.10, 389.22 - 377.0, 436.05 - 428.10, 395.72 - 389.22, fill = C_PDD, col = NA)
    rect_pt(488.45, 389.22 - 377.0, 496.40 - 488.45, 395.72 - 389.22, fill = C_NPHD, col = NA)
    draw_texts(anchors_D)
  }

  ## ============================ render full board ============================
  W <- 550.107; H <- 635.368
  panels <- list(
    list(ox = 0,     oy = 0,     w = 550.107, h = 181.8,   draw = draw_A),
    list(ox = 0,     oy = 181.8, w = 272.5,   h = 195.2,   draw = draw_B),
    list(ox = 272.5, oy = 181.8, w = 277.607, h = 195.2,   draw = draw_C),
    list(ox = 0,     oy = 377.0, w = 550.107, h = 258.368, draw = draw_D)
  )
  render_page_pt(file.path("output", "FigS1", "FigS1_QC"), W, H, panels, dpi = 300)

  tabA <- do.call(rbind, lapply(seq_along(ORDER), function(i) {
    s <- ORDER[i]
    data.frame(panel = "A", sample = s, item = "median", metric = c("gene_log10", "count_log10", "mt_log10"),
               value = c(median(cells[[s]]$gene), median(cells[[s]]$count), median(cells[[s]]$mt)))
  }))
  tabA <- rbind(tabA, data.frame(panel = "A", sample = ORDER, item = "mt_p90_raw_pct",
                                 metric = "mt", value = as.numeric(mt_p90)))
  tabA <- rbind(tabA, data.frame(panel = "A", sample = ORDER, item = "n_cells",
                                 metric = "cells", value = as.numeric(vapply(cells, function(x) length(x$gene), 0.0))))
  tabB <- data.frame(panel = "B", sample = "ALL", item = "KDE_envelope_last_above_pct",
                     metric = "mt", value = 10^last_above)
  sev_long <- data.frame(panel = "C", sample = rep(donors, times = length(score_cols)),
                         item = rep(score_cols, each = length(donors)),
                         metric = "rank_0to1", value = as.vector(sev))
  dodge_long <- do.call(rbind, lapply(seq_along(COL_X), function(c) {
    dg <- dodges[[c]]
    data.frame(panel = "C", sample = donors[as.integer(names(dg))],
               item = paste0("dodge_x_col", c),
               metric = "offset_units", value = unname(unlist(dg)))
  }))
  tabD <- do.call(rbind, lapply(seq_along(SAMPLE_ORDER), function(i) {
    data.frame(panel = "D", sample = SAMPLE_ORDER[i], item = "median",
               metric = MLABS, value = vapply(panels_data, function(p) p$meds[i], 0.0))
  }))
  tab_all <- rbind(tabA, tabB, sev_long, dodge_long, tabD)
  write.csv(tab_all, file.path("output", "FigS1", "FigS1_QC_values.csv"),
            row.names = FALSE)
})
