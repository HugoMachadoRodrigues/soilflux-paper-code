## Figure 2 -- the 2x2 of hard and soft constraints, drawn as a 2x2.
##
## The design of the experiment is encoded by POSITION, not by a colour key:
## rows are the output head, columns are whether the physics residuals are on.
## Colour is spent on one thing only -- whether a curve is physically possible.
##
## Each cell shows the same held-out horizon, so the four cells differ in
## nothing except the two factors. The accuracy figure printed in each cell is
## the test-set value over all 2,616 observations, and the point of putting it
## there is that three of the four are nearly identical while the curves are
## not remotely alike.
source("_design.R")

C   <- readRDS("cache_cells.rds")
POR <- C$porosity
met <- C$metrics

key <- c(M2 = "M2", M1 = "M1", M3 = "M3", M4 = "M4")
HEAD <- c(M1 = "monotone integral", M2 = "monotone integral",
          M3 = "free output head",  M4 = "free output head")
PHYS <- c(M2 = "physics residuals  OFF", M3 = "physics residuals  OFF",
          M1 = "physics residuals  ON",  M4 = "physics residuals  ON")

d <- C$curves
d$head <- factor(HEAD[d$model], levels = c("monotone integral", "free output head"))
d$phys <- factor(PHYS[d$model],
                 levels = c("physics residuals  OFF", "physics residuals  ON"))
d$lcol  <- ifelse(d$model == "M1", PAL[["hard"]], PAL[["ink"]])
d$over  <- pmax(d$theta, POR)      # for the ribbon above the porosity ceiling
d$under <- pmin(d$theta, 0)        # and the one below zero

## per-cell furniture
r2 <- setNames(met$R2_pooled, substr(met$model, 1, 2))
cell <- data.frame(
  model = c("M2", "M1", "M3", "M4"),
  verdict = c("exceeds the pore space it has,\nand runs dry below zero",
              "stays inside the pore space;\nstill crosses zero past pF 6",
              "far above the pore space;\ncannot go negative, by read-out",
              "collapses to θ = 0 everywhere;\nevery constraint met, vacuously"),
  vcol = c(PAL[["flag"]], PAL[["hard"]], PAL[["flag"]], PAL[["flag"]]),
  stringsAsFactors = FALSE)
cell$head <- factor(HEAD[cell$model], levels = levels(d$head))
cell$phys <- factor(PHYS[cell$model], levels = levels(d$phys))
cell$r2lab <- sprintf("pooled R²  %.3f", r2[cell$model])
cell$r2lab[cell$model == "M4"] <- sprintf("pooled R²  %.2f", r2["M4"])

obs <- C$obs

p <- ggplot(d, aes(pF, theta)) +
  ## the physically available band, drawn once as context
  annotate("rect", xmin = -2, xmax = 7.6, ymin = 0, ymax = POR,
           fill = PAL[["panel"]], colour = NA) +
  ## violations, in the one colour reserved for them
  geom_ribbon(aes(ymin = POR, ymax = over), fill = PAL[["flag"]], alpha = 0.30) +
  geom_ribbon(aes(ymin = under, ymax = 0),  fill = PAL[["flag"]], alpha = 0.30) +
  ## the ceiling and the floor
  annotate("segment", x = -2, xend = 7.6, y = POR, yend = POR,
           colour = PAL[["ink3"]], linewidth = 0.4, linetype = "22") +
  annotate("segment", x = -2, xend = 7.6, y = 0, yend = 0,
           colour = PAL[["ink3"]], linewidth = 0.4) +
  geom_line(aes(colour = lcol), linewidth = 0.85) +
  geom_point(data = obs, aes(pF, theta), inherit.aes = FALSE,
             shape = 21, size = 1.3, fill = "white", colour = PAL[["ink"]],
             stroke = 0.4) +
  ## what the cell shows, said in the cell
  geom_text(data = cell, aes(x = -1.7, y = 1.11, label = r2lab),
            inherit.aes = FALSE, hjust = 0, vjust = 1, size = 2.45,
            family = FONT_M, colour = PAL[["ink"]]) +
  geom_text(data = cell, aes(x = -1.7, y = 0.99, label = verdict, colour = vcol),
            inherit.aes = FALSE, hjust = 0, vjust = 1, size = 2.25,
            family = FONT, lineheight = 1.15) +
  ## name the ceiling once, in the cell where it is first crossed
  geom_text(data = cell[cell$model == "M2", ],
            aes(x = 7.45, y = POR + 0.04, label = "porosity"),
            inherit.aes = FALSE, hjust = 1, vjust = 0, size = 2.1,
            family = FONT, colour = PAL[["ink3"]]) +
  scale_colour_identity() +
  facet_grid(head ~ phys, switch = "y") +
  scale_x_continuous(breaks = seq(-2, 7, 3), limits = c(-2, 7.6)) +
  scale_y_continuous(limits = c(-0.13, 1.14), breaks = seq(0, 0.8, 0.4)) +
  labs(x = "pF", y = expression(theta~(m^3~m^-3)),
       title = "Accuracy cannot tell these four models apart. Physics can.",
       subtitle = paste0(
         "One held-out ", tolower(C$texture), " horizon, predicted over the whole ",
         "domain the model is asked about. Grey band: the water the soil can\n",
         "physically hold, from zero to its porosity (",
         sprintf("%.2f", POR), " m³ m⁻³). Red: predictions outside it. ",
         "Circles: the seven measured points."),
       caption = paste0(
         "Only the monotone integral keeps the curve inside the pore space, and only the residuals stop\n",
         "the free head collapsing \u2014 neither substitutes for the other. The pooled R\u00b2 of the three\n",
         "non-degenerate cells spans just ",
         sprintf("%.3f", max(r2[c("M1","M2","M3")]) - min(r2[c("M1","M2","M3")])),
         ", which is why the curves, and not the accuracy, separate them.")) +
  theme_fig(8.6) +
  theme(strip.placement = "outside",
        strip.text.y.left = element_text(angle = 90, family = FONT_S,
                                         size = 8.8, colour = PAL[["ink"]]),
        strip.text.x = element_text(family = FONT_S, size = 8.8, hjust = 0.5,
                                    colour = PAL[["ink"]],
                                    margin = margin(b = 4)),
        panel.spacing = unit(9, "pt"),
        panel.grid.major.x = element_blank())

save_fig(p, "fig02_constraints", 7.2, 5.4)
