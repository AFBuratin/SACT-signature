sim <- function(seed = 1, plant = TRUE) {
  set.seed(seed)
  g <- c(sact_genes(), sprintf("GENE%04d", 1:3000))
  n <- 1500
  rate <- rexp(length(g), 1 / 2)                       # gene-level expression
  m <- matrix(rpois(length(g) * n, rate), length(g), n, dimnames = list(g, paste0("c", 1:n)))
  clu <- rep(c("A", "B", "C"), each = n / 3)
  smp <- rep(c("s1", "s2"), times = n / 2)
  sact <- sact_genes()
  if (plant) m[sact, clu == "A"] <- m[sact, clu == "A"] + rpois(sum(sact %in% g) * sum(clu == "A"), 6)   # planted SACT state
  list(m = Matrix::Matrix(m, sparse = TRUE), clu = clu, smp = smp)
}

test_that("signature has 36 genes", expect_length(sact_genes(), 36))

test_that("a planted SACT cluster is called SACT-enriched, others are not", {
  s <- sim()
  r <- sact_score(s$m, cluster = s$clu, sample = s$smp, n_random = 30, verbose = FALSE)
  cl <- setNames(r$clusters$call, r$clusters$group)
  expect_equal(unname(cl["A"]), "SACT-enriched")
  expect_equal(unname(cl[c("B", "C")]), c("not enriched", "not enriched"))
  expect_equal(mean(r$cells$SACT_high), 0.25, tolerance = 0.01)
})

test_that("a sample-wide shift is not called a SACT cluster", {
  s <- sim(2, plant = FALSE)
  sact <- sact_genes()
  hi <- s$smp == "s1"                                        # every cell of sample s1 high in SACT genes
  s$m[sact, hi] <- s$m[sact, hi] + 6
  clu <- ifelse(s$smp == "s1" & s$clu != "A", "s1-cluster", s$clu)   # a cluster made mostly of s1 cells
  r <- sact_score(s$m, cluster = clu, sample = s$smp, n_random = 30, verbose = FALSE)
  cl <- setNames(r$clusters$call, r$clusters$group)
  expect_equal(unname(cl["s1-cluster"]), "enriched, but driven by sample (not within samples)")
})

test_that("random gene sets match the signature size and never contain it", {
  s <- sim()
  sets <- SACTscore:::.random_sets(s$m, sact_genes(), 5)
  expect_true(all(lengths(sets) == length(sact_genes())))
  expect_false(any(unlist(sets) %in% sact_genes()))
})
