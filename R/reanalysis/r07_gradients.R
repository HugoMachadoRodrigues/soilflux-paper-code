## r07_gradients.R -- how large is each loss term's gradient? (PROTOCOL.md,
## amendment 4). Training data only; nothing is fitted or selected.
##
## For the monotone head at the published coefficients (gamma = 1), the global
## L2 norm of the gradient of each weighted term -- data, lambda3*S1,
## lambda4*S2, lambda5*S3, lambda6*S4 -- with respect to every trainable
## weight, before the optimiser's clipping (Adam, clipnorm = 1 per variable).
## Mean over 20 training batches of 256 observations, collocation drawn as in
## fit_swrc (1,500 points per set, seed 2026 + batch), training mode on.
## Evaluated at two states:
##   init  -- a fresh network, seed 2026;
##   fit   -- the saved gamma = 1 fit of each seed in `models` (S1 with a mask
##            per knot, soilFlux 0.2.0) and, once they exist, in `models_a4`.
## and, for each state, with S1 in both forms (s1_dropout TRUE / FALSE).
source("_common.R")
tf <- tensorflow::tf
S  <- load_sets(); trd <- S$train; rm(S)
sc <- fit_minmax(trd, X_INPUTS); K <- 64L; kg <- seq(0, 1, length.out = K)
ob <- soilFlux:::make_obs_matrices(trd, X_INPUTS, sc, K = K, knot_grid = kg,
                                   pf_left = -2, pf_right = 7.6, wet_split_cm = NULL)
stopifnot(all(c("Xseq", "pf", "y") %in% names(ob)))
raw <- as.data.frame(lapply(trd[, X_INPUTS, drop = FALSE], as.numeric))
L <- norouzi_lambdas("norouzi")
NB <- 20L

colloc <- function(seed) {
  rs <- build_residual_sets(raw, X_INPUTS, S1 = S_COLLOC, S2 = S_COLLOC, S3 = S_COLLOC,
                            S4 = S_COLLOC, pF0_pos = PF0_POS, pF1_neg = PF1_NEG, seed = seed)
  lapply(rs[c("set1", "set2", "set3", "set4")], residual_to_tensors, scaler = sc, K = K,
         knot_grid = kg, pf_left = -2, pf_right = 7.6)
}

norms <- function(net, s1_dropout) {
  set.seed(2026L); tensorflow::set_random_seed(2026L)
  n <- dim(ob$Xseq)[1]
  out <- replicate(NB, {
    bi <- sample.int(n, 256L)
    X  <- tf$constant(ob$Xseq[bi, , , drop = FALSE], "float32")
    pf <- tf$constant(ob$pf[bi, , drop = FALSE], "float32")
    y  <- tf$constant(ob$y[bi, , drop = FALSE], "float32")
    rt <- colloc(2026L + sample.int(1e5, 1L))
    with(tf$GradientTape(persistent = TRUE) %as% tape, {
      th  <- net(list(X, pf), training = TRUE)[, 1L, drop = FALSE]
      Ld  <- tf$reduce_mean(tf$square(y[, 1L, drop = FALSE] - th))
      ph  <- compute_physics_loss(net, rt, lambda3 = L$lambda3, lambda4 = L$lambda4,
                                  lambda5 = L$lambda5, lambda6 = L$lambda6,
                                  training = TRUE, s1_dropout = s1_dropout)
      terms <- list(data = Ld, S1 = L$lambda3 * ph$L_lin, S2 = L$lambda4 * ph$L_pos,
                    S3 = L$lambda5 * ph$L_neg, S4 = L$lambda6 * ph$L_sat)
    })
    vars <- net$trainable_variables
    c(vapply(terms, function(t) {
        g <- tape$gradient(t, vars)
        g <- Filter(Negate(is.null), g)
        if (!length(g)) 0 else as.numeric(tf$linalg$global_norm(g))
      }, 1),
      setNames(vapply(terms, function(t) as.numeric(t), 1), paste0("value_", names(terms))))
  })
  rowMeans(out)
}

rows <- list()
net0 <- build_swrc_model(n_covariates = length(X_INPUTS), K = K, monotone = TRUE)$theta_model
for (s1d in c(TRUE, FALSE))
  rows[[length(rows) + 1L]] <- data.frame(state = "init", tree = NA, seed = 2026L,
                                          s1_dropout = s1d, t(norms(net0, s1d)))
for (tree in c("models", "models_a4")) for (sd0 in 2026:2028) {
  id <- sprintf("monotone_phys_l4-1000_l5-1000_in_s%d", sd0)
  d  <- file.path(B, tree)
  if (!swrc_model_exists(d, id)) next
  f <- load_swrc_model(dir = d, name = id)
  for (s1d in c(TRUE, FALSE))
    rows[[length(rows) + 1L]] <- data.frame(state = "fit", tree = tree, seed = sd0,
                                            s1_dropout = s1d, t(norms(f$theta_model, s1d)))
}
G <- do.call(rbind, rows)
saveRDS(G, file.path(B, "models_a4", "gradient_norms.rds"))
options(width = 200); print(G, digits = 3, row.names = FALSE)
