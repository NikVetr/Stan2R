bb_data <- function(n = 50, n_groups = 5, seed = 1) {
  set.seed(seed)
  list(n = n, k = sample(1:30, n, replace = TRUE), x = rep(0L, n), n_groups = n_groups,
       group = sample(1:n_groups, n, replace = TRUE))
}

test_that("the README beta-binomial model runs in every mode", {
  skip_if_no_stanc()
  stan_code <- readLines(model_path("beta-binomial"))
  dat <- bb_data()
  prior <- run_code(parse_Stan(stan_code, dat = dat, post_pred_sim = FALSE, sim = TRUE), dat)
  expect_named(prior, c("n", "k", "x", "n_groups", "group", "k_scaled", "theta_intercept", "theta_slope",
                        "theta_group", "theta_group_sd", "conc_offset", "theta", "mu", "conc", "shape1", "shape2"))
  expect_true(all(prior$x >= 0 & prior$x <= dat$k))
  expect_gt(prior$theta_group_sd, 0)

  samps <- data.frame(theta_intercept = 0.2, theta_slope = -0.1, theta_group_sd = 0.5, conc_offset = 2)
  for (j in 1:5) samps[[paste0("theta_group.", j)]] <- j / 10
  post <- run_code(parse_Stan(stan_code, dat = dat, samps = samps, sample_index = 1), dat)
  expect_equal(post$theta_group, (1:5) / 10)
  dens <- run_code(parse_Stan(stan_code, dat = dat, samps = samps, sample_index = 1, sim = FALSE), dat)
  shape1 <- dens$shape1
  shape2 <- dens$shape2
  expect_equal(dens$x, choose(dat$k, dat$x) * beta(dat$x + shape1, dat$k - dat$x + shape2) / beta(shape1, shape2))
})

test_that("CmdStan column names with brackets are read too", {
  skip_if_no_stanc()
  code <- "parameters { matrix[2, 2] m; vector[3] v; } model { to_vector(m) ~ std_normal(); v ~ std_normal(); }"
  samps <- data.frame(`m[1,1]` = 1, `m[2,1]` = 2, `m[1,2]` = 3, `m[2,2]` = 4, `v[1]` = 5, `v[2]` = 6, `v[3]` = 7,
                      check.names = FALSE)
  out <- run_code(tr(code, "posterior_predictive", samps = samps), list())
  expect_equal(out$m, matrix(1:4, 2))
  expect_equal(out$v, 5:7)
})

test_that("bounded priors are truncated, and student_t keeps location and scale", {
  skip_if_no_stanc()
  code <- "parameters { real<lower=0> s; real<lower=1, upper=3> u; real t; }
           model { s ~ student_t(3, 0, 2.5); u ~ normal(0, 5); t ~ student_t(5, 10, 0.1); }"
  lines <- code_lines(tr(code))
  expect_true("s <- abs(0 + 2.5 * rt(1, 3))" %in% lines)
  expect_true("u <- rtruncated(1, function(q, ...) pnorm(q, 0, 5, ...), function(p, ...) qnorm(p, 0, 5, ...), 1, 3)" %in% lines)
  draws <- replicate(2000, unlist(run_code(tr(code), list(), seed = NULL)))
  expect_true(all(draws["s", ] > 0))
  expect_true(all(draws["u", ] > 1 & draws["u", ] < 3))
  expect_equal(median(draws["t", ]), 10, tolerance = 0.01)
  expect_equal(median(draws["s", ]), 2.5 * qt(0.75, 3), tolerance = 0.1)
})

test_that("a truncation whose normaliser depends on parameters is flagged", {
  skip_if_no_stanc()
  code <- "parameters { real m; real<lower=0> theta; } model { m ~ normal(0, 1); theta ~ normal(m, 1); }"
  expect_warning(stan2r(stan_program(code), "prior_predictive"), "normalising constant depends on other parameters")
  code_ok <- "parameters { real<lower=0> tau; real<lower=0> s; } model { tau ~ normal(0, 1); s ~ normal(0, tau); }"
  expect_no_warning(stan2r(stan_program(code_ok), "prior_predictive"))
})

test_that("prior draws are scheduled before the quantities that use them", {
  skip_if_no_stanc()
  code <- "parameters { real log_tau; vector[3] theta; }
           transformed parameters { real tau = exp(log_tau); }
           model { theta ~ normal(0, tau); log_tau ~ normal(0, 1); }"
  lines <- code_lines(tr(code))
  pos <- function(pattern) grep(pattern, lines)[1]
  expect_lt(pos("^log_tau <- rnorm"), pos("^tau <- exp"))
  expect_lt(pos("^tau <- exp"), pos("^theta <- rnorm"))
})

test_that("mixtures draw a component, and density mode mixes densities", {
  skip_if_no_stanc()
  code <- "data { int N; vector[N] y; } parameters { real<lower=0, upper=1> w; }
           model { for (n in 1:N) target += log_sum_exp(log(w) + normal_lpdf(y[n] | -5, 1), log1m(w) + normal_lpdf(y[n] | 5, 1)); }"
  dat <- list(N = 2000, y = rep(0, 2000))
  out <- run_code(tr(code, dat = dat), dat)
  expect_equal(mean(out$y > 0), 1 - out$w, tolerance = 0.05)
  samps <- data.frame(w = 0.25)
  dens <- run_code(tr(code, "posterior_density", dat = dat, samps = samps), dat)
  expect_equal(dens$y[1], 0.25 * dnorm(0, -5) + 0.75 * dnorm(0, 5))
})

test_that("unsupported constructs stop with the construct and its line", {
  skip_if_no_stanc()
  cases <- list(
    list(code = "data { vector[2] y; } parameters { real mu; } model { y ~ normal(mu, 1); }",
         construct = "parameter without a prior", line = 1L),
    list(code = "parameters { real mu; }\ntransformed parameters { real e = exp(mu); }\nmodel {\n  e ~ normal(0, 1);\n}",
         construct = "~ on transformed parameter", line = 4L),
    list(code = "parameters { real mu; }\nmodel {\n  mu ~ normal(0, 1);\n  target += -mu^4;\n}",
         construct = "free-form target increment", line = 4L),
    list(code = "parameters { real<lower=0> s; }\nmodel {\n  log(s) ~ normal(0, 1);\n}",
         construct = "expression on left of ~", line = 3L))
  for (cs in cases) {
    err <- tryCatch(tr(cs$code), error = function(e) e)
    expect_s3_class(err, "stan2r_unsupported")
    expect_equal(err$construct, cs$construct)
    expect_equal(err$line, cs$line)
  }
})

test_that("posterior modes skip priors and keep transformed parameters", {
  skip_if_no_stanc()
  code <- "parameters { real log_s; } transformed parameters { real s = exp(log_s); }
           model { target += -log_s^2; }"
  out <- run_code(tr(code, "posterior_predictive", samps = data.frame(log_s = log(2))), list())
  expect_equal(out$s, 2)
})

test_that("user-defined functions, _rng and derived draws", {
  skip_if_no_stanc()
  stan_code <- readLines(model_path("syn_functions"))
  dat <- list(N = 4000, y = rep(0, 4000), b = rep(0L, 4000))
  code <- parse_Stan(stan_code, dat = dat, post_pred_sim = FALSE)
  expect_match(code, "two_normals_draw__ <- function(y, w, m)", fixed = TRUE)
  expect_match(code, "m <- rtruncated_reject(1, function(n) shifted_exp_rng(0.5, 2), 0, Inf)", fixed = TRUE)
  out <- run_code(code, dat)
  expect_gt(out$m, 0.5)
  expect_equal(mean(out$y < 0), 0.3 * pnorm(out$m) + 0.7 * pnorm(-out$m), tolerance = 0.05)
})

test_that("affine left-hand sides are inverted, with Jacobians and bounds", {
  skip_if_no_stanc()
  stan_code <- readLines(model_path("syn_affine"))
  dat <- list(N = 3, s2 = c(1, 2, 3), nu = 4)
  expect_warning(code <- stan2r(stan_program(stan_code), "prior_predictive", dat = dat), "parameter-dependent factor")
  draws <- replicate(3000, unlist(run_code(code, dat, seed = NULL)[c("r", "theta", "sigma")]))
  expect_true(all(abs(draws["r", ]) < 1))
  expect_true(all(draws[2:4, ] > 0 & draws[2:4, ] < 1))
  expect_equal(unname(quantile(draws["r", ], c(0.1, 0.5, 0.9))), 2 * qbeta(c(0.1, 0.5, 0.9), 2, 2) - 1, tolerance = 0.05)
  dens_code <- suppressWarnings(stan2r(stan_program(stan_code), "posterior_density", dat = dat,
                                       samps = data.frame(r = 0, `theta[1]` = 0.5, `theta[2]` = 0.5, `theta[3]` = 0.5,
                                                          sigma = 1.5, check.names = FALSE)))
  out <- run_code(dens_code, dat)
  x <- 4 * dat$s2 / 1.5^2
  expect_equal(out$s2, dchisq(x, 4) * 4 / 1.5^2)
})

test_that("likelihood terms reached through local variables are not dropped", {
  skip_if_no_stanc()
  code <- "data { int N; vector[N] y; } parameters { real mu; }
           model { mu ~ normal(0, 1); { vector[N] ll; for (n in 1:N) ll[n] = -0.5 * square(y[n] - mu); target += sum(ll); } }"
  err <- tryCatch(tr(code, "posterior_density", samps = data.frame(mu = 0)), error = function(e) e)
  expect_s3_class(err, "stan2r_unsupported")
  expect_equal(err$construct, "free-form target increment")
  code_tp <- "data { int N; vector[N] y; } parameters { real mu; } transformed parameters { vector[N] r = y - mu; }
              model { mu ~ normal(0, 1); r ~ normal(0, 1); }"
  err <- tryCatch(tr(code_tp, "posterior_predictive", samps = data.frame(mu = 0)), error = function(e) e)
  expect_s3_class(err, "stan2r_unsupported")
  expect_match(conditionMessage(err), "computed from observed data")
})

# Stan's semantics for the cases below: the target is the sum of every density term, a sampling
# statement on an expression scores the expression, and T[L, U] and declared bounds both restrict
# the support (Stan Reference Manual, "Statements" and "Truncated distributions").

test_that("affine left-hand sides invert to the value whose expression was drawn", {
  skip_if_no_stanc()
  # with the normal draw fixed at z, the returned x must satisfy f(x) = z for the Stan expression f
  z <- 0.7
  forms <- list("x - 1" = function(x) x - 1, "x + 1" = function(x) x + 1, "1 - x" = function(x) 1 - x,
                "(x - 3) / 2" = function(x) (x - 3) / 2, "(3 - x) / 2" = function(x) (3 - x) / 2,
                "-(x - 1)" = function(x) -(x - 1), "2 * x - 3" = function(x) 2 * x - 3,
                "-x - 2" = function(x) -x - 2, "(x - 1) * 4 + 2" = function(x) (x - 1) * 4 + 2,
                "5 - 2 * x" = function(x) 5 - 2 * x)
  fixed_draw <- function(code, dat = list()) {
    env <- new.env()
    env$dat <- dat
    env$rnorm <- function(n, mean = 0, sd = 1) mean + sd * rep(z, n)
    eval(parse(text = code), envir = env)
    env$out
  }
  for (f in names(forms)) {
    out <- fixed_draw(tr(paste0("parameters { real x; } model { ", f, " ~ normal(0, 1); }")))
    expect_equal(forms[[f]](out$x), z, info = f)
  }
  # observed outcomes are inverted the same way
  out <- fixed_draw(tr("data { real y; } parameters { real mu; } model { mu ~ normal(0, 1); y - 1 ~ normal(mu, 1); }",
                       dat = list(y = 0)), list(y = 0))
  expect_equal(out$y - 1, out$mu + z)
  # and the density of the expression is scored at the same point
  dens <- run_code(tr("data { real y; } parameters { real mu; } model { mu ~ normal(0, 1); (y - 3) / 2 ~ normal(mu, 1); }",
                      "posterior_density", dat = list(y = 4), samps = data.frame(mu = 0.25)), list(y = 4))
  expect_equal(dens$y, dnorm((4 - 3) / 2, 0.25, 1) / 2)
  # a subtracted offset maps the declared bound too: x > 0 means x - 1 > -1
  code <- tr("parameters { real<lower=0> x; } model { x - 1 ~ normal(0, 1); }")
  xs <- vapply(run_many(code, list(), 4000, seed = 11), `[[`, 0, "x")
  expect_true(all(xs > 0))
  expect_gt(ks.test(xs - 1, function(q) (pnorm(q) - pnorm(-1)) / (1 - pnorm(-1)))$p.value, 1e-3)
})

unsupported_construct <- function(code, ...) {
  err <- tryCatch(tr(code, ...), error = function(e) e)
  expect_s3_class(err, "stan2r_unsupported")
  err$construct
}

test_that("truncated priors are drawn from T[L, U] intersected with the declared bounds", {
  skip_if_no_stanc()
  trunc_cdf <- function(lo, hi, mu = 0) function(q) (pnorm(q, mu) - pnorm(lo, mu)) / (pnorm(hi, mu) - pnorm(lo, mu))
  cases <- list(list(code = "parameters { real<lower=0> x; } model { x ~ normal(0, 1) T[-1, 1]; }", lo = 0, hi = 1, mu = 0),
                list(code = "parameters { real<lower=0> x; } model { x ~ normal(0, 1) T[, 1]; }", lo = 0, hi = 1, mu = 0),
                list(code = "parameters { real<lower=0, upper=1> x; } model { x ~ normal(0.5, 1) T[0, ]; }", lo = 0, hi = 1, mu = 0.5),
                list(code = "parameters { real<upper=2> x; } model { x ~ normal(0, 1) T[1, 3]; }", lo = 1, hi = 2, mu = 0))
  for (cs in cases) {
    code <- tr(cs$code)
    xs <- vapply(run_many(code, list(), 3000, seed = 12), `[[`, 0, "x")
    expect_true(all(xs >= cs$lo & xs <= cs$hi), info = cs$code)
    expect_gt(ks.test(xs, trunc_cdf(cs$lo, cs$hi, cs$mu))$p.value, 1e-3, label = cs$code)
  }
  # bounds known only from data are intersected in the generated code
  dat <- list(L = 0.5, a = -1)
  code <- tr("data { real L; real a; } parameters { real<lower=L> x; } model { x ~ normal(0, 1) T[a, ]; }", dat = dat)
  expect_match(code, "pmax(a, L)", fixed = TRUE)
  xs <- vapply(run_many(code, dat, 2000, seed = 13), `[[`, 0, "x")
  expect_true(all(xs >= 0.5))
  # no overlap: Stan has no valid value either
  expect_equal(unsupported_construct("parameters { real<lower=2> x; } model { x ~ normal(0, 1) T[-1, 1]; }"),
               "truncation outside declared bounds")
  # a declared bound that cuts into T[L, U] leaves a parameter-dependent normaliser behind
  expect_warning(stan2r(stan_program("parameters { real m; real<lower=0> x; } model { m ~ normal(0, 1); x ~ normal(m, 1) T[-1, 1]; }"),
                        "prior_predictive"), "normalising constant depends on other parameters")
  expect_no_warning(stan2r(stan_program("parameters { real m; real<lower=-2> x; } model { m ~ normal(0, 1); x ~ normal(m, 1) T[-1, 1]; }"),
                           "prior_predictive"))
})

test_that("observations outside T[L, U] have density zero", {
  skip_if_no_stanc()
  code <- "data { int N; vector[N] y; } parameters { real mu; } model { mu ~ normal(0, 1); y ~ normal(mu, 1) T[0, 1]; }"
  dat <- list(N = 3, y = c(2, 0.5, -0.1))
  for (mode in c("posterior_density", "prior_density")) {
    out <- run_code(tr(code, mode, dat = dat, samps = data.frame(mu = 0)), dat)
    mu <- out$mu
    expect_equal(out$y, c(0, dnorm(0.5, mu, 1) / (pnorm(1, mu) - pnorm(0, mu)), 0), info = mode)
  }
  # discrete: T[1, ] includes 1 and excludes 0
  code_d <- "data { int N; array[N] int y; } parameters { real<lower=0> lam; } model { lam ~ exponential(1); y ~ poisson(lam) T[1, ]; }"
  dat_d <- list(N = 3, y = c(0L, 1L, 3L))
  out <- run_code(tr(code_d, "posterior_density", dat = dat_d, samps = data.frame(lam = 2)), dat_d)
  expect_equal(out$y, c(0, dpois(c(1, 3), 2) / (1 - dpois(0, 2))))
  # one-sided truncation through a CDF without a native R form
  code_g <- "data { real y; } parameters { real<lower=0> s; } model { s ~ exponential(1); y ~ double_exponential(0, s) T[, 1]; }"
  for (y in c(1.5, 0.2)) {
    out <- run_code(tr(code_g, "posterior_density", dat = list(y = y), samps = data.frame(s = 2)), list(y = y))
    expected <- if (y > 1) 0 else exp(-abs(y) / 2) / 4 / (1 - 0.5 * exp(-1 / 2))
    expect_equal(out$y, expected, info = y)
  }
})

test_that("ordinal outcomes use the cutpoints of their own observation", {
  skip_if_no_stanc()
  cuts <- matrix(c(-1, 1, -2, 0, 0, 3), 3, byrow = TRUE)
  probs <- function(eta, c, link) -diff(c(1, link(eta - c), 0))
  for (dist in c("ordered_logistic", "ordered_probit")) {
    link <- if (dist == "ordered_logistic") plogis else pnorm
    code <- sprintf("data { array[3] int y; vector[3] eta; array[3] vector[2] cuts; } model { y ~ %s(eta, cuts); }", dist)
    dat <- list(y = c(1L, 2L, 3L), eta = c(0, 0.5, 1), cuts = cuts)
    out <- run_code(tr(code, "prior_density", dat = dat), dat)
    expected <- vapply(1:3, function(i) probs(dat$eta[i], cuts[i, ], link)[dat$y[i]], 0)
    expect_equal(out$y, expected, info = dist)
    # draws: each observation's category frequencies follow its own cutpoints
    draws <- vapply(run_many(tr(code, dat = dat), dat, 4000, seed = 5), `[[`, numeric(3), "y")
    for (i in 1:3) {
      fit <- chisq.test(tabulate(draws[i, ], 3), p = probs(dat$eta[i], cuts[i, ], link))
      expect_gt(fit$p.value, 1e-3, label = paste(dist, i))
    }
  }
  # a scalar eta with an array outcome draws one category per element
  code <- "data { array[3] int y; real eta; vector[2] c; } model { y ~ ordered_probit(eta, c); }"
  dat <- list(y = c(1L, 1L, 1L), eta = 0, c = c(-1, 1))
  expect_length(run_code(tr(code, dat = dat), dat)$y, 3)
})

test_that("a drawn variable with several density factors is an error, whatever their order", {
  skip_if_no_stanc()
  repeated <- list(
    "parameters { real x; } model { x ~ normal(0, 1); x ~ normal(10, 1); }",
    "parameters { real x; } model { x ~ normal(10, 1); x ~ normal(0, 1); }",
    "parameters { vector[2] b; } model { b ~ normal(0, 5); b[1] ~ normal(0, 1); }",
    "parameters { vector[2] b; } model { b[1] ~ normal(0, 1); b ~ normal(0, 5); }",
    "parameters { real x; } model { target += normal_lpdf(x | 0, 1) + normal_lpdf(x | 10, 1); }",
    "parameters { real x; } model { x ~ normal(0, 1); target += normal_lpdf(x | 10, 1); }",
    "parameters { real x; } model { for (k in 1:2) x ~ normal(0, 1); }",
    "parameters { vector[3] b; } model { for (n in 1:3) { b[n] ~ normal(0, 1); b[n] ~ normal(1, 1); } }",
    "parameters { vector[3] b; } model { for (n in 1:2) b[n] ~ normal(0, 1); for (n in 2:3) b[n] ~ normal(1, 1); }",
    "parameters { vector[3] b; } model { b[1:2] ~ normal(0, 1); b[2:3] ~ normal(1, 1); }",
    "parameters { vector[4] b; } model { b[{1, 3}] ~ normal(0, 1); b[{3, 4}] ~ normal(1, 1); }")
  for (code in repeated) {
    for (mode in c("prior_predictive", "prior_density")) {
      expect_equal(unsupported_construct(code, mode), "repeated density factors", info = paste(code, mode))
    }
  }
  # observed data are drawn in the predictive modes
  dat <- list(N = 3, y = c(0, 0, 0))
  code <- "data { int N; vector[N] y; } parameters { real mu; }
           model { mu ~ normal(0, 1); for (n in 1:N) y[n] ~ normal(mu, 1); y ~ normal(0, 10); }"
  expect_equal(unsupported_construct(code, dat = dat), "repeated density factors")
  expect_equal(unsupported_construct(code, "posterior_predictive", dat = dat, samps = data.frame(mu = 0)),
               "repeated density factors")
  # a data index cannot be shown to pick different elements
  code_idx <- "data { int N; array[N] int idx; vector[N] y; } parameters { real mu; }
               model { mu ~ normal(0, 1); for (n in 1:N) y[idx[n]] ~ normal(mu, 1); }"
  expect_equal(unsupported_construct(code_idx, dat = list(N = 2, idx = 1:2, y = c(0, 0))), "repeated density factors")
  # a user-defined density without an _rng whose body has two factors for its outcome
  code_udf <- "functions { real twice_lpdf(real y, real m) { return normal_lpdf(y | m, 1) + normal_lpdf(y | -m, 1); } }
               data { real y; } parameters { real m; } model { m ~ normal(0, 1); y ~ twice(m); }"
  err <- tryCatch(tr(code_udf, dat = list(y = 0)), error = function(e) e)
  expect_s3_class(err, "stan2r_unsupported")
  expect_match(conditionMessage(err), "more than one density factor")
})

test_that("factors on different elements, exclusive branches and posterior draws are not repeated", {
  skip_if_no_stanc()
  ok <- list(
    "parameters { vector[2] b; } model { b[1] ~ normal(0, 1); b[2] ~ normal(0, 5); }",
    "parameters { vector[3] b; } model { b[1] ~ normal(0, 1); b[2:3] ~ normal(0, 5); }",
    "parameters { matrix[2, 2] m; } model { for (i in 1:2) { m[i, 1] ~ normal(0, 1); m[i, 2] ~ normal(5, 1); } }",
    "parameters { array[3] vector[2] z; } model { for (i in 1:3) for (j in 1:2) z[i, j] ~ normal(0, 1); }",
    "parameters { vector[4] b; } model { for (k in 1:2) b[k] ~ normal(0, 1); for (k in 3:4) b[k] ~ normal(5, 1); }",
    "parameters { vector[4] b; } model { b[{1, 3}] ~ normal(0, 1); b[{2, 4}] ~ normal(5, 1); }")
  for (code in ok) expect_type(tr(code), "character")
  dat <- list(T = 4, y = rep(0, 4))
  ar_first <- "data { int T; vector[T] y; } parameters { real<lower=0> s; }
               model { s ~ exponential(1); y[1] ~ normal(0, s); for (t in 2:T) y[t] ~ normal(y[t - 1], s); }"
  ar_last <- "data { int T; vector[T] y; } parameters { real<lower=0> s; }
              model { s ~ exponential(1); for (t in 1:(T - 1)) y[t] ~ normal(0, s); y[T] ~ normal(y[T - 1], s); }"
  for (code in c(ar_first, ar_last)) expect_true(all(is.finite(run_code(tr(code, dat = dat), dat)$y)))
  branches <- "data { int N; array[N] int c; vector[N] y; } parameters { real mu; }
               model { mu ~ normal(0, 1); for (n in 1:N) { if (c[n]) y[n] ~ normal(mu, 1); else y[n] ~ normal(0, 1); } }"
  dat_b <- list(N = 2, c = c(1L, 0L), y = c(0, 0))
  expect_true(all(is.finite(run_code(tr(branches, dat = dat_b), dat_b)$y)))
  # parameters fixed by a posterior draw are not drawn, so their priors are not combined
  twice <- "parameters { real x; } model { x ~ normal(0, 1); x ~ normal(10, 1); }"
  expect_equal(run_code(tr(twice, "posterior_predictive", samps = data.frame(x = 4)), list())$x, 4)
})

test_that("density modes multiply every factor of an observed variable", {
  skip_if_no_stanc()
  code <- "data { int N; vector[N] y; } parameters { real mu; }
           model { mu ~ normal(0, 1); y ~ normal(mu, 1); y[2] ~ normal(0, 10); target += normal_lpdf(y | 1, 2); }"
  dat <- list(N = 2, y = c(0.3, -1.2))
  out <- run_code(tr(code, "posterior_density", dat = dat, samps = data.frame(mu = 0.5)), dat)
  expect_equal(out$y, dnorm(dat$y, 0.5, 1) * c(1, dnorm(-1.2, 0, 10)) * dnorm(dat$y, 1, 2))
})

test_that("posterior draws must name every cell of the declared shape exactly once", {
  skip_if_no_stanc()
  code <- "data { int N; vector[N] y; } parameters { vector[N] theta; matrix[2, 2] m; }
           model { theta ~ normal(0, 1); to_vector(m) ~ std_normal(); y ~ normal(theta, 1); }"
  dat <- list(N = 3, y = c(0, 0, 0))
  m <- c(`m[1,1]` = 1, `m[2,1]` = 2, `m[1,2]` = 3, `m[2,2]` = 4)
  post <- function(theta, m_cols = m) {
    samps <- as.data.frame(as.list(c(theta, m_cols)), check.names = FALSE)
    tr(code, "posterior_predictive", dat = dat, samps = samps)
  }
  theta <- c(`theta[1]` = 0.1, `theta[2]` = 0.2, `theta[3]` = 0.3)
  expect_equal(run_code(post(theta), dat)$theta, c(0.1, 0.2, 0.3))
  # problems visible in the columns themselves stop the translation
  expect_error(post(theta[-2]), "missing 1 column\\(s\\): theta\\[2\\]")
  expect_error(post(theta, m[-2]), "missing 1 column\\(s\\): m\\[2,1\\]")
  expect_error(post(c(theta, `theta.1.` = 0.5)), "more than one column for theta\\[1\\]")
  expect_error(post(c(`theta[0]` = 0, theta)), "index below 1")
  expect_error(post(c(theta = 0.1)), "'theta' have 0 indices, but it is declared \\(line 1\\) with 1")
  # a literal size is checked during translation, a size from data when the script runs
  expect_error(post(theta, m[c(1, 3)]), "size 1 x 2, but its declaration has size 2 x 2: missing m\\[2,1\\]")
  expect_error(run_code(post(theta[1]), dat), "size 1, but its declaration has size 3: missing theta\\[2\\]")
  expect_error(run_code(post(c(theta, `theta[4]` = 0.4)), dat), "extra theta\\[4\\]")
})

test_that("a Cholesky correlation factor with no prior is uniform in its below-diagonal entries", {
  skip_if_no_stanc()
  code <- "parameters { cholesky_factor_corr[3] L; array[2] cholesky_factor_corr[4] A; } model { }"
  r <- tr(code)
  expect_false(grepl("rlkj_corr_cholesky", r))
  outs <- run_many(r, list(), 4000)
  # Stan's density is constant in L[2, 1] and in L[3, 1:2], which lies in the unit disc: so
  # L[2, 1] ~ U(-1, 1) and |L[3, 1:2]|^2 ~ U(0, 1). LKJ(1) would give E[L[2, 1]^2] = 1/4, not 1/3.
  l21 <- vapply(outs, function(o) o$L[2, 1], 0)
  expect_gt(ks.test(l21, "punif", -1, 1)$p.value, 1e-3)
  expect_gt(ks.test(vapply(outs, function(o) sum(o$L[3, 1:2]^2), 0), "punif")$p.value, 1e-3)
  # the fourth row of each array element lies in the unit ball: P(|x|^2 <= q) = q^(3/2)
  a4 <- vapply(outs, function(o) sum(o$A[2, 4, 1:3]^2), 0)
  expect_gt(ks.test(a4, function(q) q^1.5)$p.value, 1e-3)
  for (i in 1:2) {
    expect_equal(diag(tcrossprod(outs[[1]]$A[i, , ])), rep(1, 4))
    expect_true(all(outs[[1]]$A[i, , ][upper.tri(diag(4))] == 0))
  }
})
