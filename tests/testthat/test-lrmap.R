# small simulated sections use short shifts on purpose and are below the size the shift null needs: the checks
# for both (min_shift warning, min_blocks) and the extra shifts (max_shifts) are off here and tested on their own
lrmap <- function(..., min_blocks = 0, max_shifts = 0, tail = FALSE)
  suppressWarnings(lrmap::lrmap(..., min_blocks = min_blocks, max_shifts = max_shifts, tail = tail))

sim <- lrmap_simulate("touch", size = 600, n_clusters = 4, seed = 3)
Y <- t(as.matrix(sim$counts)) * (100 / sim$lib); tc <- match(sim$types, sort(unique(sim$types)))
box <- c(min(sim$coords[, 1]), diff(range(sim$coords[, 1])) + 1e-6, min(sim$coords[, 2]), diff(range(sim$coords[, 2])) + 1e-6)
pairLR <- data.frame(ligand = "L", receptor = "R")
fit1 <- function(...) lrmap(sim$counts, sim$coords, sim$types, pairLR, lib = sim$lib, B = 20, min_shift = 150, verbose = FALSE, ...)

test_that("the lr table: subunits, coverage, duplicates", {
  tb <- lrmap:::.lr_table(data.frame(ligand = c("A", "A", "B", "C"), receptor = c("R", "R", "R1_R2", "X"),
                                     receptor_subunits = c(NA, NA, "R1_R2", NA)), c("A", "B", "R", "R1", "R2"))
  expect_equal(tb$n, 3); expect_equal(tb$n_covered, 2); expect_equal(tb$table$rg[[2]], c("R1", "R2"))
})

test_that("complex entities: minimum over ligand subunits, mean over receptor subunits", {
  lrc <- data.frame(ligand = "L_G1", receptor = "R_G2", ligand_subunits = "L_G1", receptor_subunits = "R_G2")
  f <- lrmap(sim$counts, sim$coords, sim$types, lrc, lib = sim$lib, B = 5, min_shift = 150, scales = "contact",
             min_det = 0, verbose = FALSE)
  y <- t(as.matrix(sim$counts[c("L", "G1", "R", "G2"), ])) * 100 / sim$lib
  ref <- sim$counts[1:2, ]; ref[1, ] <- pmin(y[, "L"], y[, "G1"]); ref[2, ] <- (y[, "R"] + y[, "G2"]) / 2
  rownames(ref) <- c("lig", "rec")
  g <- lrmap(ref, sim$coords, sim$types, data.frame(ligand = "lig", receptor = "rec"), lib = rep(100, ncol(ref)), B = 5,
             min_shift = 150, scales = "contact", min_det = 0, verbose = FALSE)
  expect_equal(f$table$score, g$table$score, tolerance = 1e-10)
})

test_that("contact score equals a direct sum over k nearest neighbours", {
  f <- fit1(scales = "contact")
  nn <- RANN::nn2(sim$coords, k = 9); d0 <- median(nn$nn.dists[, -1]); cap <- 3 * d0
  b <- which(tc == 2); num <- 0; nv <- 0
  for (i in b) {
    j <- nn$nn.idx[i, -1]; d <- nn$nn.dists[i, -1]; k <- d <= cap; if (!any(k)) next
    w <- exp(-d[k] / d0); nv <- nv + 1
    num <- num + Y[i, "R"] * sum(w * (tc[j[k]] == 1) * Y[j[k], "L"]) / sum(w)
  }
  expect_equal(f$table$score[f$table$sender == "A" & f$table$receiver == "B"], unname(num / nv), tolerance = 1e-10)
})

test_that("grid score equals the blurred ligand share read at receivers, and the blur is a Gaussian", {
  f <- fit1(scales = "paracrine")
  gr <- lrmap:::.grid(sim$coords, box, 25, 8); nc <- gr$nx * gr$ny
  Tf <- lrmap:::.blur(lrmap:::.bin_sum(matrix(1, nrow(Y), 1), gr$lin, nc), gr)[, 1]; tau <- 0.1 * median(Tf[gr$lin])
  a <- tc == 1; Fa <- lrmap:::.blur(lrmap:::.bin_sum(matrix(Y[a, "L"]), gr$lin[a], nc), gr)[, 1]
  b <- tc == 2; ok <- Tf[gr$lin[b]] >= tau
  ref <- sum((Y[b, "R"] * Fa[gr$lin[b]] / Tf[gr$lin[b]])[ok]) / sum(ok)
  expect_equal(f$table$score[f$table$sender == "A" & f$table$receiver == "B"], ref, tolerance = 1e-10)
  M <- matrix(0, nc, 1); M[sample(nc, 30), 1] <- 1; Bm <- matrix(lrmap:::.blur(M, gr), gr$nx); M2 <- matrix(M, gr$nx)
  i0 <- 7; j0 <- 9; r <- ceiling(3 * 25 / 8); refb <- 0
  for (x in max(1, i0 - r):min(gr$nx, i0 + r)) for (y in max(1, j0 - r):min(gr$ny, j0 + r))
    refb <- refb + M2[x, y] * exp(-0.5 * ((x - i0)^2 + (y - j0)^2) * 64 / 625)
  expect_equal(Bm[i0, j0], refb, tolerance = 1e-10)
})

test_that("the leak operator removes planted leak to first order", {
  s <- lrmap_simulate("touch", size = 600, n_clusters = 4, leak = 0.05, leak_R = TRUE, seed = 4)
  tcs <- match(s$types, sort(unique(s$types)))
  lw <- lrmap:::.leak_W(lrmap:::.lk_edges(s$coords, 8), tcs, lrmap:::.leak_mats(s$leak, sort(unique(s$types))))
  E <- matrix(ifelse(tcs == 1, 16, 0) / 3, ncol = 1); Yl <- E + as.matrix(lw$W %*% E)
  Yc <- Yl - as.matrix(lw$W %*% Yl); b <- tcs == 2
  expect_lt(max(abs(Yc[b] - E[b])), 0.01 * max(Yl[b]))
})

test_that("cell order, reader input and repeat runs give the same results", {
  f <- fit1(); p <- sample(ncol(sim$counts))
  f2 <- lrmap(sim$counts[, p], sim$coords[p, ], sim$types[p], pairLR, lib = sim$lib[p], B = 20, min_shift = 150, verbose = FALSE)
  rd <- function(genes) sim$counts[intersect(genes, rownames(sim$counts)), , drop = FALSE]
  f3 <- lrmap(rd, sim$coords, sim$types, pairLR, lib = sim$lib, B = 20, min_shift = 150, verbose = FALSE)
  expect_equal(f$table, f2$table); expect_equal(f$table, f3$table); expect_equal(f$coloc, f3$coloc)
  tp <- f$table[f$table$sender == "A" & f$table$receiver == "B" & f$table$scale == "contact", ]
  expect_gt(tp$z, 2); expect_equal(nrow(f$coloc), 3 * 12)
  expect_true(all(lrmap_results(f, "niche")$scale == "niche"))
})

test_that("the Rust backend equals the R backend (scores, null, variance), with and without leak", {
  skip_if_not_installed("lrmaprs")
  s <- lrmap_simulate("touch", size = 600, n_clusters = 4, leak = 0.05, leak_R = TRUE, seed = 5)
  for (lk in list(NULL, s$leak)) {
    a <- lrmap(s$counts, s$coords, s$types, s$lr, lib = s$lib, B = 25, min_shift = 150, verbose = FALSE, leak = lk,
               backend = "r", z_cand = -Inf)
    b <- lrmap(s$counts, s$coords, s$types, s$lr, lib = s$lib, B = 25, min_shift = 150, verbose = FALSE, leak = lk,
               backend = "rust", z_cand = -Inf)
    c2 <- lrmap(s$counts, s$coords, s$types, s$lr, lib = s$lib, B = 25, min_shift = 150, verbose = FALSE, leak = lk,
                backend = "rust", threads = 2, z_cand = -Inf)
    expect_equal(b$table, a$table, tolerance = 1e-9); expect_equal(b$coloc, a$coloc, tolerance = 1e-9)
    expect_equal(c2$table, b$table)
  }
})

test_that("lrmap_leak recovers planted leak and matches edgeicg's estimate", {
  s <- lrmap_simulate("touch", size = 900, n_clusters = 8, leak = 0.08, n_genes = 150, seed = 6)
  lk <- lrmap_leak(s$counts, s$coords, s$types, s$lib, verbose = FALSE)        # defaults on both sides
  med <- stats::median(lk$lambda_raw, na.rm = TRUE)               # planted 0.08 between every touching type pair
  expect_true(med > 0.04 && med < 0.12)
  skip_if_not_installed("edgeicg")
  f <- edgeicg::edgeicg(s$counts, s$coords, s$types, lib = s$lib, calibrate = FALSE, attribute = FALSE,
                        backend = "r", verbose = FALSE)
  P <- f$pairs; ref <- data.frame(receiver = f$types[P$receiver], sender = f$types[P$sender], lambda = P$lambda, mu = P$mu)
  m <- merge(lk, ref, by = c("receiver", "sender"))
  expect_equal(nrow(m), nrow(ref))
  raw <- if (is.null(P$lambda_raw)) P$lambda else P$lambda_raw; rmu <- if (is.null(P$mu_raw)) P$mu else P$mu_raw
  ref$lambda_r <- raw; ref$mu_r <- rmu; m <- merge(lk, ref, by = c("receiver", "sender"))
  expect_equal(m$lambda_raw, m$lambda_r, tolerance = 1e-6); expect_equal(m$mu_raw, m$mu_r, tolerance = 1e-6)
  if (!is.null(P$leak_status)) {                     # edgeicg with pooling: same pooled values and support
    expect_equal(m$lambda.x, m$lambda.y, tolerance = 1e-6); expect_equal(m$mu.x, m$mu.y, tolerance = 1e-6)
    expect_equal(m$status, P$leak_status[match(paste(m$receiver, m$sender), paste(ref$receiver, ref$sender))])
  }
})

test_that("leak removal: spill_edges equal to the default graph give the same result; cell order does not matter", {
  s <- lrmap_simulate("touch", size = 600, n_clusters = 4, leak = 0.05, leak_R = TRUE, seed = 5)
  run <- function(...) lrmap(s$counts, s$coords, s$types, s$lr, lib = s$lib, B = 15, min_shift = 150, leak = s$leak,
                             backend = "r", verbose = FALSE, ...)
  a <- run(); e <- lrmap:::.lk_edges(s$coords, 8)
  b <- run(spill_edges = data.frame(recv = e$recv, send = e$send, w = e$w))
  expect_equal(a$table, b$table)
  p <- sample(ncol(s$counts)); inv <- order(p)
  c2 <- lrmap(s$counts[, p], s$coords[p, ], s$types[p], s$lr, lib = s$lib[p], B = 15, min_shift = 150, leak = s$leak,
              backend = "r", verbose = FALSE, spill_edges = data.frame(recv = inv[e$recv], send = inv[e$send], w = e$w))
  expect_equal(a$table, c2$table)
})

test_that("the expression-only null matches label shuffles; far-apart types are called on expression only", {
  s <- lrmap_simulate("far", size = 900, n_clusters = 10, seed = 8)
  f <- lrmap(s$counts, s$coords, s$types, s$lr, lib = s$lib, B = 20, min_shift = 150, backend = "r", verbose = FALSE,
             scales = c("contact", "niche", "expression"))
  ex <- f$table[f$table$scale == "expression", ]
  # Monte Carlo: shuffle the type labels, recompute mean L in A x mean R in B
  y <- t(as.matrix(s$counts[c("L", "R"), ])) * 100 / s$lib
  r1 <- ex[ex$ligand == "L" & ex$receptor == "R" & ex$sender == "A" & ex$receiver == "B", ]
  r2 <- ex[ex$ligand != "L", ][1, ]
  set.seed(3)
  for (r in list(r1, r2)) {
    yy <- if (r$ligand == "L") y else t(as.matrix(s$counts[c(r$ligand, r$receptor), ])) * 100 / s$lib
    perm <- replicate(2000, { tp <- sample(s$types); mean(yy[tp == r$sender, 1]) * mean(yy[tp == r$receiver, 2]) })
    expect_equal(r$null_mean, mean(perm), tolerance = 0.03)
    zmc <- (r$score - mean(perm)) / stats::sd(perm)
    expect_lt(abs(r$z - zmc), 0.1 * max(1, abs(zmc)))
  }
  cmp <- lrmap_compare(f)
  lr1 <- cmp[cmp$sender == "A" & cmp$receiver == "B" & cmp$ligand == "L" & cmp$receptor == "R", ]
  expect_equal(lr1$class, "expression only")
  expect_false(lr1$types_colocated)
})

test_that("min_shift shorter than the widest kernel reach warns", {
  s <- lrmap_simulate("touch", size = 600, n_clusters = 4, seed = 2)
  expect_warning(lrmap::lrmap(s$counts, s$coords, s$types, s$lr, lib = s$lib, B = 5, min_shift = 150,
                              scales = "niche", verbose = FALSE, min_blocks = 0, max_shifts = 0), "min_shift")
  expect_no_warning(lrmap::lrmap(s$counts, s$coords, s$types, s$lr, lib = s$lib, B = 5, min_shift = 200,
                                 scales = c("contact", "paracrine"), verbose = FALSE, min_blocks = 0, max_shifts = 0))
})

test_that("a cell type with a single cell does not break leak removal or the expression scale", {
  s <- lrmap_simulate("touch", size = 600, n_clusters = 4, leak = 0.05, seed = 9)
  s$types[1] <- "E"; s$lr <- rbind(s$lr[, 1:2], data.frame(ligand = "L", receptor = "G1_G2"))
  s$lr$receptor_subunits <- ifelse(s$lr$receptor == "G1_G2", "G1_G2", s$lr$receptor)
  expect_no_error(lrmap(s$counts, s$coords, s$types, s$lr, lib = s$lib, B = 5, min_shift = 150, leak = s$leak,
                        scales = c("contact", "expression"), verbose = FALSE))
})

test_that("fold is NA, not huge, when the expectation is not positive, and 0 for a negative score", {
  expect_equal(lrmap:::.ratio(c(1, -2, 3, -1), c(2, 0, -1, 2)), c(0.5, NA, NA, 0))
})

test_that("p-values are empirical; tests near the floor get more shifts and the earlier shifts stay the same", {
  s <- lrmap_simulate("touch", size = 900, n_clusters = 8, induce = 3, seed = 11)
  run <- function(...) lrmap(s$counts, s$coords, s$types, s$lr, lib = s$lib, scales = "contact", min_shift = 200,
                             backend = "r", verbose = FALSE, ...)
  a <- run(B = 40); b <- run(B = 40, max_shifts = 400)
  expect_true(all(a$table$n_shifts == 40)); expect_true(all(a$table$p >= 1 / 41 - 1e-12))
  expect_equal(a$table$z_type, b$table$z_type)                      # z from the first B shifts in both
  tp <- function(f) f$table[f$table$ligand == "L" & f$table$sender == "A" & f$table$receiver == "B", ]
  expect_equal(tp(b)$n_shifts, 400); expect_lt(tp(b)$p_type, tp(a)$p_type); expect_gte(tp(b)$p_type, 1 / 401 - 1e-12)
  same <- b$table$n_shifts == 40                                     # not refined: identical to the plain run
  expect_true(any(same)); expect_equal(b$table$p_type[same], a$table$p_type[same])
  # a refined test's p equals the one from a plain run with that many shifts (no sampling-variance smoothing)
  c2 <- run(B = 400); w <- !same & b$table$n_shifts == 400
  V0 <- abs(b$table$p_type[w] - c2$table$p_type[w]) < 1e-12
  expect_gt(mean(V0), 0.5)
  expect_equal(lrmap:::.exceed(c(1, 1), rbind(c(0, 1, 2), c(0, 1, 2)), c(0, 1)), c(2, sum(pnorm(c(-1, 0, 1)))))
})

test_that("a scale with too few independent neighbourhoods is skipped; the random number stream is untouched", {
  set.seed(42); u1 <- runif(1); set.seed(42)
  expect_warning(expect_warning(f <- lrmap::lrmap(sim$counts, sim$coords, sim$types, pairLR, lib = sim$lib, B = 10,
                                                  min_shift = 150, scales = c("contact", "niche"), verbose = FALSE,
                                                  max_shifts = 0), "niche not tested"), "min_shift")
  expect_equal(runif(1), u1)
  expect_equal(f$settings$skipped, "niche"); expect_equal(unique(f$table$scale), "contact")
  expect_equal(lrmap:::.n_blocks(cbind(c(0, 10, 310), c(0, 10, 0)), 150), 2)
  s1 <- lrmap:::.shifts(50, box, 150, 3); s2 <- lrmap:::.shifts(500, box, 150, 3); expect_equal(s2[1:50, ], s1)
})

test_that("leak = TRUE fits on the graph it removes on, and the coefficients used are returned", {
  s <- lrmap_simulate("touch", size = 900, n_clusters = 8, leak = 0.08, n_genes = 150, seed = 6)
  e <- lrmap:::.lk_edges(s$coords, 5); E <- data.frame(recv = e$recv, send = e$send, w = 1)
  run <- function(leak) lrmap(s$counts, s$coords, s$types, s$lr, lib = s$lib, B = 5, min_shift = 150, scales = "contact",
                              leak = leak, spill_edges = E, k = 6, verbose = FALSE)
  a <- run(TRUE); lk <- lrmap_leak(s$counts, s$coords, s$types, s$lib, spill_edges = E, k = 6, verbose = FALSE)
  b <- run(lk)
  expect_equal(a$table, b$table); expect_equal(a$leak$lambda, lk$lambda); expect_equal(attr(lk, "design")$k, 6)
  expect_null(lrmap(s$counts, s$coords, s$types, s$lr, lib = s$lib, B = 5, min_shift = 150, scales = "contact", verbose = FALSE)$leak)
})

test_that("leak pooling: low-contact pairs get the receiver's pooled value; pool = 'none' leaves them uncorrected", {
  s <- lrmap_simulate("touch", size = 900, n_clusters = 8, leak = 0.08, n_genes = 150, seed = 6)
  lk <- lrmap_leak(s$counts, s$coords, s$types, s$lib, min_cells = 30, verbose = FALSE)
  expect_false(anyNA(lk$lambda)); expect_true(all(lk$lambda >= 0 & lk$lambda <= 1))
  ok <- lk$status == "ok"; expect_true(all(lk$support[ok] >= 30))
  w <- lk$support[ok] / (lk$support[ok] + 30)                          # shrinkage weight of the pair's own estimate
  pooled <- (lk$lambda[ok] - w * lk$lambda_raw[ok]) / (1 - w)
  expect_true(all(pooled >= min(lk$lambda_raw[ok]) - 1e-12 & pooled <= max(lk$lambda_raw[ok]) + 1e-12))
  ln <- lrmap_leak(s$counts, s$coords, s$types, s$lib, min_cells = 30, pool = "none", verbose = FALSE)
  expect_true(all(is.na(ln$lambda[ln$status != "ok"]))); expect_equal(ln$lambda[ln$status == "ok"], ln$lambda_raw[ln$status == "ok"])
  q1 <- lrmap_leak(s$counts, s$coords, s$types, s$lib, min_cells = 30, pool = "q1", verbose = FALSE)
  expect_true(all(q1$lambda[q1$status != "ok"] <= lk$lambda[lk$status != "ok"] + 1e-12))
  # lrmap: supplied coefficients all outside the physical range are not used (same result as without leak)
  bad <- s$leak; bad$lambda <- 5; bad$mu <- 0
  f0 <- lrmap(s$counts, s$coords, s$types, s$lr, lib = s$lib, B = 5, min_shift = 150, scales = "contact", verbose = FALSE)
  f1 <- lrmap(s$counts, s$coords, s$types, s$lr, lib = s$lib, B = 5, min_shift = 150, scales = "contact", leak = bad, verbose = FALSE)
  expect_equal(f0$table$score, f1$table$score)
})

test_that("lrmap_local averages to the table's score (no leak removal)", {
  f <- lrmap(sim$counts, sim$coords, sim$types, pairLR, lib = sim$lib, B = 5, min_shift = 150, backend = "r",
                    scales = c("contact", "paracrine", "niche"), verbose = FALSE)
  for (s in c("contact", "paracrine", "niche")) {
    loc <- lrmap_local(sim$counts, sim$coords, sim$types, "A", "B", "L", "R", s, lib = sim$lib)
    row <- f$table[f$table$sender == "A" & f$table$receiver == "B" & f$table$scale == s, ]
    expect_equal(mean(loc$local[sim$types == "B"]), row$score, tolerance = 1e-10)
  }
})

test_that("lrmap_local with the fit's leak averages to the leak-corrected score", {
  s <- lrmap_simulate("touch", size = 600, n_clusters = 4, leak = 0.05, n_genes = 60, seed = 5)
  e <- lrmap:::.lk_edges(s$coords, 5); E <- data.frame(recv = e$recv, send = e$send, w = 1)
  f <- lrmap(s$counts, s$coords, s$types, pairLR, lib = s$lib, B = 5, min_shift = 150, backend = "r", leak = s$leak,
             leak_min_support = 5, spill_edges = E, scales = c("contact", "paracrine"), verbose = FALSE)
  expect_true(any(f$leak$status == "ok"))                    # the small section has enough contact at this support
  f0 <- lrmap(s$counts, s$coords, s$types, pairLR, lib = s$lib, B = 5, min_shift = 150, backend = "r",
              scales = "contact", verbose = FALSE)
  for (sc in c("contact", "paracrine")) {
    loc <- lrmap_local(s$counts, s$coords, s$types, "A", "B", "L", "R", sc, lib = s$lib, leak = f$leak, spill_edges = E)
    row <- f$table[f$table$sender == "A" & f$table$receiver == "B" & f$table$scale == sc, ]
    expect_equal(mean(loc$local[s$types == "B"]), row$score, tolerance = 1e-10)
  }
  expect_false(isTRUE(all.equal(f$table$score[f$table$scale == "contact"], f0$table$score)))
  expect_error(lrmap_local(s$counts, s$coords, s$types, "A", "B", "L", "R", lib = s$lib, leak = TRUE), "not available")
})

test_that("valid receivers per shift: counting from the invalid bins equals counting the cells", {
  gr <- lrmap:::.grid(sim$coords, box, 25, 8); set.seed(1); nc <- gr$nx * gr$ny
  sxy <- cbind(sample(0:(gr$nx - 1), 6), sample(0:(gr$ny - 1), 6)); sxy[1, ] <- 0L
  direct <- function(valid) sapply(1:6, function(v) tabulate(tc[valid[((gr$gx - sxy[v, 1]) %% gr$nx) +
                                                                      ((gr$gy - sxy[v, 2]) %% gr$ny) * gr$nx + 1]], 4))
  few <- rep(TRUE, nc); few[sample(nc, 40)] <- FALSE; many <- runif(nc) > 0.6
  for (valid in list(few, many, rep(TRUE, nc)))
    expect_equal(lrmap:::.valid_counts(valid, gr, sxy, tc, 4), direct(valid))
})

test_that("the fitted tail gives a p below the count's floor for a strong pair, and leaves other tests alone", {
  s <- lrmap_simulate("touch", size = 900, n_clusters = 8, induce = 3, seed = 11)
  run <- function(...) lrmap(s$counts, s$coords, s$types, s$lr, lib = s$lib, scales = "contact", min_shift = 200,
                             B = 100, max_shifts = 400, verbose = FALSE, ...)
  a <- run(); b <- run(tail = TRUE)
  tp <- function(f) f$table[f$table$ligand == "L" & f$table$sender == "A" & f$table$receiver == "B", ]
  expect_false(any(a$table$tail)); expect_gte(tp(a)$p_type, 1 / 401 - 1e-12)
  expect_true(tp(b)$tail); expect_lt(tp(b)$p_type, 1 / 401)
  expect_equal(b$table$p_type[!b$table$tail], a$table$p_type[!b$table$tail]); expect_true(all(b$table$p_type <= a$table$p_type))
  # exponential sample: the fitted tail recovers a far quantile within a factor of 3; no statement below the threshold
  set.seed(1); x <- rexp(1000); top <- lrmap:::.topk(matrix(x, 1), 101)
  expect_equal(top[1, 1:3], sort(x, decreasing = TRUE)[1:3])
  p <- lrmap:::.tail_p(12, top, 1000); expect_true(p > exp(-12) / 3 && p < exp(-12) * 3)
  expect_equal(lrmap:::.tail_p(0.5, top, 1000), 1); expect_equal(lrmap:::.tail_p(12, top[, 1:10, drop = FALSE], 1000), 1)
})
