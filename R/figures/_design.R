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
  hard   = "#0F5E6B",   # monotone integral: the hard constraint
  soft   = "#C2772C",   # physics residuals: the soft constraint
  both   = "#0F5E6B",   # the proposal uses the hard colour, emphasised
  none   = "#9AA3AA",   # neither: grey, because nothing is claimed for it
  flag   = "#A3301E",   # a physical violation
  ok     = "#3C7C5A"    # a constraint satisfied
)

## ---- one colour per configuration, the same in every figure -----------------
## Colour says how strong the physics is, and nothing else: black for none,
## teal for the selected weak scale, a lighter teal ten times stronger, ochre
## for the published weights. The network head is told apart by line type or
## by the panel it sits in, never by colour, and red stays reserved for values
## that are physically impossible.
GCOL <- c(nophys  = "#1F2429",   # gamma = 0, no physics
          g0001   = "#0F5E6B",   # gamma = 0.001, selected
          g001    = "#5C9CA6",   # gamma = 0.01
          g01     = "#B39A6B",   # gamma = 0.1
          g1      = "#C2772C",   # gamma = 1, the published weights
          eq      = "#6E5A8C",   # gamma = 0.001 with the S3 equality
          clip    = "#1F2429",   # no physics, negatives set to zero (drawn dashed)
          rosetta = "#8D959D")   # Rosetta 3, the reference (drawn dashed)
gamma_col <- function(g) unname(GCOL[c(`0` = "nophys", `0.001` = "g0001", `0.01` = "g001",
                                       `0.1` = "g01", `1` = "g1")[as.character(g)]])

## ---- theme ------------------------------------------------------------------
## No panel border, no grey strip, no boxed legend. Structure comes from
## whitespace and a single hairline where one is genuinely needed.
theme_fig <- function(base = 8.4) {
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
                                       colour = PAL[["ink3"]]),
      axis.ticks        = element_line(colour = PAL[["rule"]], linewidth = 0.3),
      axis.ticks.length = unit(2.2, "pt"),
      panel.grid.minor  = element_blank(),
      panel.grid.major  = element_line(colour = PAL[["rule"]], linewidth = 0.25),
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
theme_blank <- function(base = 8.4) {
  theme_fig(base) +
    theme(axis.title = element_blank(), axis.text = element_blank(),
          axis.ticks = element_blank(),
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
