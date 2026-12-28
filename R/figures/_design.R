## _design.R -- the shared visual system for every figure in the manuscript.
##
## One place for type, colour and spacing, so the figures read as a set rather
## than as eight unrelated plots. Sourced by each fig*.R script.
##
## TYPE. Avenir Next, a humanist geometric sans: it sets a clear sans against
## the serif body text, has a real weight range, and is not the default of any
## plotting library. Registered as explicit variants so weight is chosen
## deliberately rather than faked by the renderer.
##
## COLOUR. Grey carries the structure; colour carries the argument, and only
## the argument. Deliberately few hues: a reader should never need a legend to
## learn what a colour means, because the thing is labelled where it is drawn.

suppressPackageStartupMessages({
  library(ggplot2); library(grid); library(systemfonts); library(ragg)
})

## where the reanalysis wrote its results; the article reads the amendment-4
## fits (S1 corrected, soilFlux 0.2.1) unless PTF_MODELS says otherwise
MOD <- file.path(Sys.getenv("PTF_LDM_DIR", unset = file.path(path.expand("~"), "ptf-ldm-build-v2")),
                 Sys.getenv("PTF_MODELS", unset = "models_a4"))

BASE_FONT <- "Avenir Next"
if (!any(systemfonts::system_fonts()$family == BASE_FONT)) BASE_FONT <- "Helvetica Neue"

## The variants are registered under the names the system itself gives these
## faces, so that both devices find the same type: ragg (PNG) reads the
## systemfonts registry, cairo_pdf (PDF) resolves the name through fontconfig.
## With private names (as before) cairo_pdf silently fell back to Verdana,
## which is wider, and long titles were clipped in the PDFs.
FONT   <- BASE_FONT
FONT_M <- paste(BASE_FONT, "Medium")
FONT_S <- paste(BASE_FONT, if (BASE_FONT == "Avenir Next") "Demi Bold" else "Bold")
register_variant(name = FONT_M, family = BASE_FONT, weight = "medium")
register_variant(name = FONT_S, family = BASE_FONT, weight = "semibold")

## ---- colour -----------------------------------------------------------------
PAL <- c(
  ink    = "#15181B",   # text that must be read
  ink2   = "#565E66",   # secondary text
  ink3   = "#8D959D",   # labels, ticks
  rule   = "#D6DBDF",   # hairlines
  panel  = "#F2F5F6",   # the faintest fill, for bands
  paper  = "#FFFFFF",

  ## the argument
  hard   = "#00937D",   # the selected model
  soft   = "#D97A00",   # the published penalties
  none   = "#9AA3AA",   # neither: grey, because nothing is claimed for it
  flag   = "#B3261E",   # a physical violation
  ok     = "#3C7C5A"    # a constraint satisfied
)

## ---- one colour per configuration, the same in every figure -----------------
## Violet for no physics, green for the selected weak scale, orange for the
## published weights, grey for Rosetta 3, black circles for measurements. The
## three hues and the red pass the colour-vision check (all pairs, light
## surface); line type repeats the identity. Red stays reserved for values that
## are physically impossible.
GCOL <- c(nophys  = "#4F46B8",   # gamma = 0, no physics
          g0001   = "#00937D",   # gamma = 0.001, selected
          g001    = "#7DB59F",   # gamma = 0.01
          g01     = "#D9B36B",   # gamma = 0.1
          g1      = "#D97A00",   # gamma = 1, the published weights
          eq      = "#00937D",   # gamma = 0.001 with the S3 equality (drawn dashed)
          clip    = "#4F46B8",   # no physics, negatives set to zero (drawn dashed)
          rosetta = "#767E86")   # Rosetta 3, the reference (drawn long-dashed)
GLTY <- c(nophys = "solid", g0001 = "solid", g001 = "solid", g01 = "solid", g1 = "solid",
          eq = "22", clip = "22", rosetta = "62")
## the four models compared in most figures, in one order and under one name
CORE  <- c(mono_nophys = "No physics", mono_g0001 = "Weak physics (selected)",
           mono_g1 = "Published weights", rosetta3 = "Rosetta 3")
CCOL  <- setNames(unname(GCOL[c("nophys", "g0001", "g1", "rosetta")]), CORE)
CLTY  <- setNames(unname(GLTY[c("nophys", "g0001", "g1", "rosetta")]), CORE)
## texture groups, coarse to fine, from the USDA classes
TGRP <- c("Sand" = "Sands", "Loamy Sand" = "Sands", "Sandy Loam" = "Sandy loam", "Loam" = "Loam",
          "Silt Loam" = "Silt loam", "Silt" = "Silt loam", "Sandy Clay Loam" = "Clay loams",
          "Clay Loam" = "Clay loams", "Silty Clay Loam" = "Clay loams",
          "Sandy Clay" = "Clays", "Silty Clay" = "Clays", "Clay" = "Clays")
TLEV <- c("Sands", "Sandy loam", "Loam", "Silt loam", "Clay loams", "Clays")
FC <- 2.53; WP <- 4.18            # one-third bar and 15 bar, in pF
gamma_col <- function(g) unname(GCOL[c(`0` = "nophys", `0.001` = "g0001", `0.01` = "g001",
                                       `0.1` = "g01", `1` = "g1")[as.character(g)]])

## ---- theme ------------------------------------------------------------------
## No panel border, no grey strip, no boxed legend. Structure comes from
## whitespace and a single hairline where one is genuinely needed.
theme_fig <- function(base = 9) {
  theme_minimal(base_size = base, base_family = FONT) +
    theme(
      text              = element_text(colour = PAL[["ink"]]),
      plot.title        = element_text(family = FONT_S, size = base + 1.4,
                                       colour = PAL[["ink"]],
                                       margin = margin(b = 2), hjust = 0),
      plot.subtitle     = element_text(family = FONT, size = base - 0.3,
                                       colour = PAL[["ink2"]], lineheight = 1.25,
                                       margin = margin(b = 7), hjust = 0),
      plot.caption      = element_text(family = FONT, size = base - 1.1,
                                       colour = PAL[["ink3"]], hjust = 0,
                                       lineheight = 1.25, margin = margin(t = 6)),
      plot.title.position   = "plot",
      plot.caption.position = "plot",
      axis.title        = element_text(family = FONT, size = base - 0.4,
                                       colour = PAL[["ink2"]]),
      axis.text         = element_text(family = FONT, size = base - 0.9,
                                       colour = PAL[["ink2"]]),
      axis.ticks        = element_line(colour = PAL[["rule"]], linewidth = 0.3),
      axis.ticks.length = unit(2.2, "pt"),
      panel.grid.minor  = element_blank(),
      panel.grid.major  = element_line(colour = "#E9ECEE", linewidth = 0.25),
      axis.line         = element_line(colour = PAL[["ink3"]], linewidth = 0.3),
      panel.background  = element_blank(),
      plot.background   = element_rect(fill = PAL[["paper"]], colour = NA),
      strip.background  = element_blank(),
      strip.text        = element_text(family = FONT_S, size = base - 0.2,
                                       colour = PAL[["ink"]], hjust = 0,
                                       margin = margin(b = 3)),
      legend.position   = "none",            # label where it is drawn instead
      plot.margin       = margin(4, 4, 4, 4)
    )
}

## A blank canvas for schematics: no axes, no grid, just coordinates to draw in.
theme_blank <- function(base = 9) {
  theme_fig(base) +
    theme(axis.title = element_blank(), axis.text = element_blank(),
          axis.ticks = element_blank(), axis.line = element_blank(),
          panel.grid = element_blank(),
          panel.grid.major = element_blank(),   # set by name: theme_fig() sets
          panel.grid.minor = element_blank())   # it explicitly, so the parent
                                                # being blanked does not clear it
}

## ---- helpers ----------------------------------------------------------------
## Text drawn inside a panel, in the figure's own type.
lab <- function(x, y, text, size = 2.6, family = FONT, colour = PAL[["ink"]],
                hjust = 0.5, vjust = 0.5, ...)
  annotate("text", x = x, y = y, label = text, size = size, family = family,
           colour = colour, hjust = hjust, vjust = vjust, lineheight = 1.1, ...)

XPF    <- "Suction, pF"
YTH    <- expression("Water content,"~theta~(m^3~m^-3))
minus  <- function(x) sub("^-", "\u2212", ifelse(is.na(x), NA, format(round(x, 10), trim = TRUE)))
scale_pf <- function(breaks = seq(-2, 7, 1), ...) scale_x_continuous(breaks = breaks, labels = minus, ...)
band_meas <- function(r, lo = -Inf, hi = Inf) annotate("rect", xmin = r[1], xmax = r[2], ymin = lo, ymax = hi,
                                  fill = "#E6EBEF")
zone_bad <- function(lo, hi) annotate("rect", xmin = -Inf, xmax = Inf, ymin = lo, ymax = hi,
                                      fill = PAL[["flag"]], alpha = 0.10)
## the shared key of the four models, at the top of a figure
key_top <- theme(legend.position = "top", legend.justification = "left",
                 legend.title = element_blank(), legend.key.width = unit(26, "pt"),
                 legend.text = element_text(size = 8.2, colour = PAL[["ink"]]),
                 legend.margin = margin(0, 0, 2, 0), legend.box.margin = margin(0, 0, 0, 0))
## spread labels that would overlap, keeping their order
spread <- function(y, gap) { o <- order(y); v <- y[o]
  for (i in seq_along(v)[-1]) v[i] <- max(v[i], v[i - 1] + gap)
  v <- v - (mean(v) - mean(y)); y[o] <- v; y }

save_fig <- function(p, name, w, h, dir = ".") {
  ggsave(file.path(dir, paste0(name, ".png")), p, width = w, height = h,
         units = "in", dpi = 400, device = ragg::agg_png, bg = "white")
  ## written to a temporary file and copied, then checked: overwriting a PDF in
  ## a synced folder (OneDrive) occasionally left an empty file
  tmp <- tempfile(fileext = ".pdf")
  ggsave(tmp, p, width = w, height = h, units = "in", device = cairo_pdf, bg = "white")
  out <- file.path(dir, paste0(name, ".pdf"))
  stopifnot(file.size(tmp) > 0, file.copy(tmp, out, overwrite = TRUE),
            file.size(out) == file.size(tmp))
  message(sprintf("  %s  %.1f x %.1f in", name, w, h))
}
