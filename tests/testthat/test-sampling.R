# Tests for the 0.3.0 changes to the sample stage:
#  * no subject-local (mix[2]) proposals in the sample stage
#  * efficient proposal built once, from adapt samples only
#  * pdist_update_n deprecated
#  * epsilon not tuned in the sample stage

# A cheap likelihood so run_stage can be exercised without rtdists.
cheap_ll <- function(x, data) {
  sum(stats::dnorm(x, log = TRUE))
}

# sampled_forstmann has its data stripped; reattach and swap in cheap_ll.
make_sampler <- function() {
  s <- sampled_forstmann
  s$data <- forstmann
  s$ll_func <- cheap_ll
  s
}


test_that("set_mix default in sample stage has no subject-local component", {
  expect_message(mix <- set_mix("sample", NULL), "mix has been set")
  expect_equal(mix, c(0.1, 0, 0.9))
})

test_that("set_mix defaults for burn and adapt are unchanged", {
  expect_equal(suppressMessages(set_mix("burn", NULL)), c(0.5, 0.5, 0))
  expect_equal(suppressMessages(set_mix("adapt", NULL)), c(0.5, 0.5, 0))
})

test_that("set_mix forces mix[2] to 0 in sample stage and keeps the sum", {
  expect_warning(mix <- set_mix("sample", c(0.1, 0.2, 0.7)), "mix\\[2\\]")
  expect_equal(mix, c(0.1, 0, 0.9))
  expect_equal(sum(mix), 1)
})

test_that("set_mix accepts a user mix with mix[2] == 0 silently", {
  expect_silent(mix <- set_mix("sample", c(0.3, 0, 0.7)))
  expect_equal(mix, c(0.3, 0, 0.7))
})

test_that("set_mix leaves user mix alone outside the sample stage", {
  expect_silent(mix <- set_mix("burn", c(0.2, 0.8, 0)))
  expect_equal(mix, c(0.2, 0.8, 0))
})


test_that("set_proposal only builds the proposal on the first iteration", {
  s <- make_sampler()
  expect_identical(set_proposal(1, "burn", s, NA), list())
  expect_identical(set_proposal(1, "adapt", s, NA), list())
  for (i in c(2, 50, 100, 500)) {
    expect_identical(set_proposal(i, "sample", s, NA), list())
  }
  prop <- set_proposal(1, "sample", s, NA)
  expect_named(prop, c("efficient_mu", "efficient_sig2"))
  expect_equal(dim(prop$efficient_mu), c(s$n_pars, s$n_subjects))
})

test_that("create_efficient ignores sample-stage draws", {
  s <- make_sampler()
  base <- create_efficient(s)
  # Corrupt every sample-stage random effect; the proposal must not change.
  sample_idx <- which(s$samples$stage == "sample")
  s$samples$alpha[, , sample_idx] <- s$samples$alpha[, , sample_idx] + 100
  expect_equal(create_efficient(s), base)
})


test_that("new_sample does not overflow when epsilon is tiny and mix[2] == 0", {
  s <- make_sampler()
  idx <- s$samples$idx
  pars <- list(
    tmu = s$samples$theta_mu[, idx],
    tsig = s$samples$theta_sig[, , idx],
    alpha = s$samples$alpha[, , idx]
  )
  prop <- create_efficient(s)
  # With the old code this epsilon made prop_density Inf and the weights NaN.
  eps <- rep(1e-200, s$n_subjects)
  set.seed(1)
  res <- new_sample(
    1, s$data, 20, pars,
    efficient_mu = prop$efficient_mu,
    efficient_sig2 = prop$efficient_sig2,
    mix_proportion = c(0.1, 0, 0.9),
    likelihood_func = cheap_ll,
    epsilon = eps,
    subjects = s$subjects
  )
  expect_length(res, s$n_pars)
  expect_false(any(is.na(res)))
})


test_that("run_stage sample: pdist_update_n warns only when set", {
  s <- make_sampler()
  expect_warning(
    suppressMessages(capture.output(
      run_stage(s, "sample", iter = 2, particles = 10,
                display_progress = FALSE, pdist_update_n = 50)
    )),
    "pdist_update_n is deprecated"
  )
  expect_no_warning(
    suppressMessages(capture.output(
      run_stage(s, "sample", iter = 2, particles = 10,
                display_progress = FALSE)
    ))
  )
})

test_that("run_stage sample: epsilon is not tuned", {
  s <- make_sampler()
  start_eps <- s$samples$epsilon[, s$samples$idx]
  set.seed(2)
  suppressMessages(capture.output(
    out <- run_stage(s, "sample", iter = 5, particles = 10,
                     display_progress = FALSE)
  ))
  new_idx <- (s$samples$idx + 1):out$samples$idx
  for (j in new_idx) {
    expect_equal(out$samples$epsilon[, j], start_eps)
  }
})

test_that("run_stage default n_unique for adapt is 500", {
  expect_equal(eval(formals(run_stage)$n_unique, list(stage = "adapt")), 500)
  expect_true(is.na(formals(run_stage)$pdist_update_n))
})

test_that("n_adapt_samples counts stored adapt samples", {
  s <- make_sampler()
  expect_equal(n_adapt_samples(s), 61)
})

test_that("run_stage adapt: warns when total adapt samples <= n_unique", {
  s <- make_sampler() # already holds 61 adapt samples
  # 61 existing + 5 requested = 66 <= 500
  expect_warning(
    suppressMessages(capture.output(
      run_stage(s, "adapt", iter = 5, particles = 10,
                display_progress = FALSE)
    )),
    "total number of adapt samples \\(66: 5 requested plus 61 existing\\)"
  )
  # Boundary: 61 + 5 == 66 is still not enough (need > n_unique unique).
  expect_warning(
    suppressMessages(capture.output(
      run_stage(s, "adapt", iter = 5, n_unique = 66, particles = 10,
                display_progress = FALSE)
    )),
    "adaptation cannot succeed"
  )
  # Existing adapt samples count: iter < n_unique but total > n_unique.
  expect_no_warning(
    suppressMessages(capture.output(
      out <- run_stage(s, "adapt", iter = 5, n_unique = 60, particles = 10,
                       display_progress = FALSE)
    ))
  )
  expect_true(is.pmwgs(out))
})

test_that("test_sampler_adapted gates on total adapt samples, not iteration", {
  s <- make_sampler() # 61 adapt samples, all unique for every subject
  # i = 1 but 61 adapt samples already exist, so adaptation is tested.
  expect_equal(test_sampler_adapted(s, n_unique = 50, i = 1)[[1]], "success")
  # Not enough adapt samples in total: skip the test.
  expect_equal(test_sampler_adapted(s, n_unique = 61, i = 1), "continue")
})
