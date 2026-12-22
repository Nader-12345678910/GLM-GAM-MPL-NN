# =============================================================================
# Merged Reproducible Simulation Suite: GLM / GAM / GLM-NN+
# Nader Fallah
#
# Combines all codes into a single shareable script.
#
# Usage:
#   1. Full run (defaults to C:/1 GLM_GAM_MLP):
#        Rscript reproduce_sim_all.R reproduce [results_dir]
#   2. Resumable driver (matches driver.R):
#        Rscript reproduce_sim_all.R driver <n> <reps> <budget_seconds> <out.csv>
#   3. Gradient check (matches gradcheck.R):
#        Rscript reproduce_sim_all.R gradcheck
#   4. Single-cell run (matches sim.R CLI):
#        Rscript reproduce_sim_all.R cell <family> <dgp> <n> <rep_from> <rep_to> <out.csv>
#   5. Source in R for interactive use / testing:
#        source("reproduce_sim_all.R")
# =============================================================================

suppressPackageStartupMessages({
  library(mgcv)
  library(nnet)
  library(MASS)
})

DEFAULT_OUT_DIR <- "C:/1 GLM_GAM_MLP"
P <- 4
NTEST <- 5000
H_GRID <- c(2, 5, 10)
LAM_GRID <- c(1e-4, 1e-3, 1e-2)   # lambda on the mean-NLL scale
R_SEL <- 2
R_FIN <- 3

# ------------------------------- DGP ----------------------------------------
graw <- list(
  `1` = list(function(X) X[, 1] - 0.8 * X[, 2] + 0.6 * X[, 3],
             function(X) -0.8 * X[, 1] + 0.5 * X[, 2] + X[, 4]),
  `2` = list(function(X) sin(pi * X[, 1]) + 1.2 * X[, 2]^2 + 0.8 * tanh(3 * X[, 3]),
             function(X) sin(pi * X[, 2]) + 1.2 * X[, 1]^2 - 0.8 * tanh(3 * X[, 4])),
  `3` = list(function(X) 0.5 * X[, 1] + 2 * X[, 1] * X[, 2] + 1.5 * X[, 3] * X[, 4],
             function(X) 0.5 * X[, 2] + 2 * X[, 2] * X[, 3] + 1.5 * X[, 1] * X[, 4]))

set.seed(1)
Xref <- matrix(runif(2e5 * P, -1, 1), ncol = P)
STD <- lapply(graw, function(l) {
  lapply(l, function(f) {
    v <- f(Xref)
    list(m = mean(v), s = sd(v))
  })
})
sig <- function(X, dgp, k, s) {
  g <- graw[[dgp]][[k]](X)
  st <- STD[[dgp]][[k]]
  s * (g - st$m) / st$s
}

CFG <- list(
  binary   = list(int = 0, s = 1.5),
  gaussian = list(int = 0, s = 1, sigma = 1),
  poisson  = list(int = 1, s = 0.7),
  nb       = list(int = 1, s = 0.7, theta = 2),
  gamma    = list(int = 1, s = 0.7, shape = 3),
  ordinal  = list(cuts = c(-1, 0, 1.2), s = 1.5),
  multinom = list(s = 1.2)
)
FAMS <- names(CFG)

draw <- function(fam, dgp, X) {
  n <- nrow(X)
  cf <- CFG[[fam]]
  d <- as.character(dgp)
  if (fam == "multinom") {
    e <- cbind(0, sig(X, d, 1, cf$s), sig(X, d, 2, cf$s))
    Pm <- exp(e - apply(e, 1, max))
    Pm <- Pm / rowSums(Pm)
    u <- runif(n)
    y <- 1 + (u > Pm[, 1]) + (u > Pm[, 1] + Pm[, 2])
    return(list(y = as.integer(y), tr = list(P = Pm)))
  }
  eta <- if (is.null(cf$int)) sig(X, d, 1, cf$s) else cf$int + sig(X, d, 1, cf$s)
  y <- switch(fam,
    binary   = rbinom(n, 1, plogis(eta)),
    gaussian = eta + rnorm(n, 0, cf$sigma),
    poisson  = rpois(n, exp(eta)),
    nb       = rnbinom(n, size = cf$theta, mu = exp(eta)),
    gamma    = rgamma(n, shape = cf$shape, rate = cf$shape / exp(eta)),
    ordinal  = {
      u <- rlogis(n)
      as.integer(1 + rowSums(outer(eta + u, cf$cuts, ">")))
    }
  )
  tr <- list(eta = eta)
  if (fam == "ordinal") {
    cum <- cbind(0, plogis(outer(cf$cuts, eta, function(a, b) a - b) |> t()), 1)
    tr$P <- cum[, -1] - cum[, -ncol(cum)]
  }
  list(y = y, tr = tr)
}

# ------------------------- likelihoods / metrics ----------------------------
nll_vec <- function(fam, y, pr) {
  switch(fam,
    binary   = {
      p <- pmin(pmax(pr$mu, 1e-12), 1 - 1e-12)
      -(y * log(p) + (1 - y) * log(1 - p))
    },
    gaussian = 0.5 * log(2 * pi * pr$sig2) + (y - pr$mu)^2 / (2 * pr$sig2),
    poisson  = -dpois(y, pr$mu, log = TRUE),
    nb       = -dnbinom(y, size = pr$theta, mu = pr$mu, log = TRUE),
    gamma    = -dgamma(y, shape = pr$shape, rate = pr$shape / pr$mu, log = TRUE),
    ordinal  = ,
    multinom = -log(pmax(pr$P[cbind(seq_along(y), y)], 1e-12))
  )
}

oracle_pr <- function(fam, tr) {
  cf <- CFG[[fam]]
  switch(fam,
    binary   = list(mu = plogis(tr$eta)),
    gaussian = list(mu = tr$eta, sig2 = cf$sigma^2),
    poisson  = list(mu = exp(tr$eta)),
    nb       = list(mu = exp(tr$eta), theta = cf$theta),
    gamma    = list(mu = exp(tr$eta), shape = cf$shape),
    ordinal  = list(P = tr$P),
    multinom = list(P = tr$P)
  )
}

cal_err <- function(fam, y, pr) {
  if (fam %in% c("ordinal", "multinom")) return(NA_real_)
  mu <- pr$mu
  b <- cut(rank(mu, ties.method = "first"), 10, labels = FALSE)
  om <- tapply(y, b, mean)
  pm <- tapply(mu, b, mean)
  w <- as.numeric(table(b)) / length(y)
  if (fam == "binary") sum(w * abs(om - pm))
  else if (fam == "gaussian") sum(w * abs(om - pm)) / sd(y)
  else sum(w * abs(om - pm) / pm)
}

ml_shape <- function(y, mu) {
  exp(optimize(function(l) sum(-dgamma(y, shape = exp(l), rate = exp(l) / mu, log = TRUE)), c(-4, 7))$minimum)
}

# ------------------------------- GLM ----------------------------------------
fit_glm <- function(fam, X, y) {
  d <- data.frame(y = y, X)
  f <- y ~ x1 + x2 + x3 + x4
  nd <- function(Xn) data.frame(Xn)
  switch(fam,
    binary   = {
      m <- glm(f, binomial, data = d)
      list(pr = function(Xn) list(mu = as.vector(predict(m, nd(Xn), type = "response"))),
           df = 5, init = list(b0 = coef(m)[1], beta = coef(m)[-1]))
    },
    gaussian = {
      m <- lm(f, data = d)
      s2 <- mean(resid(m)^2)
      list(pr = function(Xn) list(mu = as.vector(predict(m, nd(Xn))), sig2 = s2),
           df = 6, init = list(b0 = coef(m)[1], beta = coef(m)[-1]))
    },
    poisson  = {
      m <- glm(f, poisson, data = d)
      list(pr = function(Xn) list(mu = as.vector(predict(m, nd(Xn), type = "response"))),
           df = 5, init = list(b0 = coef(m)[1], beta = coef(m)[-1]))
    },
    nb       = {
      m <- MASS::glm.nb(f, data = d)
      th <- m$theta
      list(pr = function(Xn) list(mu = as.vector(predict(m, nd(Xn), type = "response")), theta = th),
           df = 6, init = list(b0 = coef(m)[1], beta = coef(m)[-1], extra = log(th)))
    },
    gamma    = {
      m <- glm(f, Gamma("log"), data = d)
      nu <- ml_shape(y, fitted(m))
      list(pr = function(Xn) list(mu = as.vector(predict(m, nd(Xn), type = "response")), shape = nu),
           df = 6, init = list(b0 = coef(m)[1], beta = coef(m)[-1], extra = log(nu)))
    },
    ordinal  = {
      d$y <- factor(y, ordered = TRUE)
      m <- MASS::polr(y ~ x1 + x2 + x3 + x4, data = d, method = "logistic")
      z <- m$zeta
      dl <- c(z[1], log(diff(z)))
      list(pr = function(Xn) list(P = predict(m, nd(Xn), type = "probs")),
           df = 7, init = list(b0 = 0, beta = m$coefficients, extra = dl))
    },
    multinom = {
      d$y <- factor(y)
      m <- nnet::multinom(y ~ x1 + x2 + x3 + x4, data = d, trace = FALSE, maxit = 500)
      list(pr = function(Xn) list(P = predict(m, nd(Xn), type = "probs")),
           df = 10, init = NULL)
    }
  )
}

# ------------------------------- GAM ----------------------------------------
fit_gam <- function(fam, X, y) {
  d <- data.frame(y = y, X)
  fs <- y ~ s(x1) + s(x2) + s(x3) + s(x4)
  nd <- function(Xn) data.frame(Xn)
  pm <- function(m) function(Xn) as.vector(predict(m, nd(Xn), type = "response"))
  ctl <- gam.control(maxit = 200)
  switch(fam,
    binary   = {
      m <- gam(fs, binomial, data = d, method = "REML", control = ctl)
      list(pr = function(Xn) list(mu = pm(m)(Xn)), df = sum(m$edf))
    },
    gaussian = {
      m <- gam(fs, gaussian, data = d, method = "REML")
      s2 <- mean(resid(m)^2)
      list(pr = function(Xn) list(mu = pm(m)(Xn), sig2 = s2), df = sum(m$edf) + 1)
    },
    poisson  = {
      m <- gam(fs, poisson, data = d, method = "REML", control = ctl)
      list(pr = function(Xn) list(mu = pm(m)(Xn)), df = sum(m$edf))
    },
    nb       = {
      m <- gam(fs, nb(), data = d, method = "REML", control = ctl)
      th <- m$family$getTheta(TRUE)
      list(pr = function(Xn) list(mu = pm(m)(Xn), theta = th), df = sum(m$edf) + 1)
    },
    gamma    = {
      m <- gam(fs, Gamma("log"), data = d, method = "REML", control = ctl)
      nu <- ml_shape(y, fitted(m))
      list(pr = function(Xn) list(mu = pm(m)(Xn), shape = nu), df = sum(m$edf) + 1)
    },
    ordinal  = {
      m <- gam(fs, family = ocat(R = 4), data = d, method = "REML", control = ctl)
      list(pr = function(Xn) list(P = predict(m, nd(Xn), type = "response")), df = sum(m$edf) + 2)
    },
    multinom = {
      d$y <- y - 1L
      m <- gam(list(y ~ s(x1) + s(x2) + s(x3) + s(x4), ~ s(x1) + s(x2) + s(x3) + s(x4)),
               family = mgcv::multinom(K = 2), data = d, method = "REML", control = ctl)
      list(pr = function(Xn) list(P = predict(m, nd(Xn), type = "response")), df = sum(m$edf))
    }
  )
}

# ------------------------- GLM-NN+ (custom penalized ML) --------------------
ne_of <- function(fam) switch(fam, nb = 1, gamma = 1, ordinal = 3, 0)

unpack <- function(th, p, H, ne) {
  i <- 1
  b0 <- th[i]; i <- i + 1
  beta <- th[i:(i + p - 1)]; i <- i + p
  w <- th[i:(i + H - 1)]; i <- i + H
  g0 <- th[i:(i + H - 1)]; i <- i + H
  G <- matrix(th[i:(i + p * H - 1)], p, H); i <- i + p * H
  ex <- if (ne > 0) th[i:(i + ne - 1)] else numeric(0)
  list(b0 = b0, beta = beta, w = w, g0 = g0, G = G, ex = ex)
}

fam_ng <- function(fam, eta, y, ex) {
  switch(fam,
    binary   = list(nll = sum(pmax(eta, 0) + log1p(exp(-abs(eta))) - y * eta),
                    ge = plogis(eta) - y, gx = numeric(0)),
    gaussian = list(nll = 0.5 * sum((y - eta)^2),
                    ge = eta - y, gx = numeric(0)),
    poisson  = {
      mu <- exp(pmin(eta, 30))
      list(nll = sum(mu - y * eta + lgamma(y + 1)), ge = mu - y, gx = numeric(0))
    },
    nb       = {
      th <- exp(ex[1]); mu <- exp(pmin(eta, 30)); lt <- log(th + mu)
      ll <- lgamma(y + th) - lgamma(th) - lgamma(y + 1) + th * log(th) - th * lt + y * eta - y * lt
      dth <- digamma(y + th) - digamma(th) + log(th) + 1 - lt - (th + y) / (th + mu)
      list(nll = -sum(ll), ge = th * (mu - y) / (th + mu), gx = -sum(dth) * th)
    },
    gamma    = {
      nu <- exp(ex[1]); r <- y * exp(-pmin(eta, 30))
      ll <- nu * log(nu) - nu * eta + (nu - 1) * log(y) - nu * r - lgamma(nu)
      dnu <- log(nu) + 1 - eta + log(y) - r - digamma(nu)
      list(nll = -sum(ll), ge = nu * (1 - r), gx = -sum(dnu) * nu)
    },
    ordinal  = {
      d <- ex; th <- cumsum(c(d[1], exp(d[2:3]))); tt <- c(-Inf, th, Inf)
      up <- tt[y + 1] - eta; lo <- tt[y] - eta; Fu <- plogis(up); Fl <- plogis(lo)
      Pp <- pmax(Fu - Fl, 1e-12); fu <- Fu * (1 - Fu); fl <- Fl * (1 - Fl)
      gth <- numeric(3)
      for (j in 1:3) gth[j] <- -sum((fu / Pp)[y == j]) + sum((fl / Pp)[y == j + 1])
      gd <- c(sum(gth), exp(d[2]) * sum(gth[2:3]), exp(d[3]) * gth[3])
      list(nll = -sum(log(Pp)), ge = (fu - fl) / Pp, gx = gd)
    }
  )
}

nn_make <- function(fam, X, y, H, lam) {
  p <- ncol(X); ne <- ne_of(fam); n <- nrow(X); last <- NULL
  ev <- function(th) {
    if (!is.null(last) && identical(last$th, th)) return(last)
    u <- unpack(th, p, H, ne)
    A <- tanh(sweep(X %*% u$G, 2, u$g0, "+"))
    eta <- as.vector(u$b0 + X %*% u$beta + A %*% u$w)
    r <- fam_ng(fam, eta, y, u$ex)
    pen <- 0.5 * lam * (sum(u$beta^2) + sum(u$w^2) + sum(u$G^2))
    de <- r$ge / n
    dZ <- (de %o% u$w) * (1 - A^2)
    g <- c(if (fam == "ordinal") 0 else sum(de),
           crossprod(X, de) + lam * u$beta,
           crossprod(A, de) + lam * u$w,
           colSums(dZ),
           as.vector(crossprod(X, dZ) + lam * u$G),
           r$gx / n)
    last <<- list(th = th, val = r$nll / n + pen, g = g)
    last
  }
  list(fn = function(th) ev(th)$val, gr = function(th) ev(th)$g)
}

nn_pred <- function(fam, th, X, H, s2 = 1) {
  p <- ncol(X); ne <- ne_of(fam); u <- unpack(th, p, H, ne)
  A <- tanh(sweep(X %*% u$G, 2, u$g0, "+"))
  eta <- as.vector(u$b0 + X %*% u$beta + A %*% u$w)
  switch(fam,
    binary   = list(mu = plogis(eta)),
    gaussian = list(mu = eta, sig2 = s2),
    poisson  = list(mu = exp(eta)),
    nb       = list(mu = exp(eta), theta = exp(u$ex[1])),
    gamma    = list(mu = exp(eta), shape = exp(u$ex[1])),
    ordinal  = {
      tt <- c(-Inf, cumsum(c(u$ex[1], exp(u$ex[2:3]))), Inf)
      cum <- plogis(outer(eta, tt, function(a, b) b - a))
      list(P = cum[, -1] - cum[, -ncol(cum)])
    }
  )
}

nn_init <- function(fam, X, y, H, r, init) {
  p <- ncol(X); ne <- ne_of(fam)
  b0 <- switch(fam,
    binary   = qlogis(min(max(mean(y), 0.02), 0.98)),
    gaussian = mean(y),
    poisson  = , nb = , gamma = log(mean(y)),
    ordinal  = 0)
  ex <- switch(fam,
    nb      = 0,
    gamma   = log(2),
    ordinal = {
      cp <- cumsum(tabulate(y, 4))[1:3] / length(y)
      th <- qlogis(pmin(pmax(cp, 0.02), 0.98))
      c(th[1], log(pmax(diff(th), 0.1)))
    },
    numeric(0))
  beta <- rnorm(p, 0, 0.05)
  w <- rnorm(H, 0, 0.1)
  if (r == 1 && !is.null(init)) {
    b0 <- unname(init$b0); beta <- unname(init$beta); w <- rep(0, H)
    if (!is.null(init$extra)) ex <- unname(init$extra)
  }
  c(b0, beta, w, rnorm(H, 0, 0.3), rnorm(p * H, 0, 0.7), ex)
}

fit_nn_once <- function(fam, X, y, H, lam, R, init) {
  ob <- nn_make(fam, X, y, H, lam)
  best <- NULL
  for (r in 1:R) {
    th0 <- nn_init(fam, X, y, H, r, init)
    o <- tryCatch(optim(th0, ob$fn, ob$gr, method = "BFGS", control = list(maxit = 300, reltol = 1e-9)),
                  error = function(e) NULL)
    if (!is.null(o) && is.finite(o$value) && (is.null(best) || o$value < best$value)) best <- o
  }
  best
}

fit_nn <- function(fam, X, y, init) {
  n <- nrow(X); iv <- sample.int(n, round(0.25 * n)); itr <- setdiff(seq_len(n), iv)
  best <- list(v = Inf)
  for (H in H_GRID) for (lam in LAM_GRID) {
    o <- fit_nn_once(fam, X[itr, , drop = FALSE], y[itr], H, lam, R_SEL, init)
    if (is.null(o)) next
    s2 <- if (fam == "gaussian") mean((y[itr] - nn_pred(fam, o$par, X[itr, , drop = FALSE], H)$mu)^2) else 1
    v <- mean(nll_vec(fam, y[iv], nn_pred(fam, o$par, X[iv, , drop = FALSE], H, s2)))
    if (is.finite(v) && v < best$v) best <- list(v = v, H = H, lam = lam)
  }
  if (!is.finite(best$v)) stop("NN selection failed")
  mk_pred <- function(par, s2) function(Xn) nn_pred(fam, par, Xn, best$H, s2)
  fin <- NULL
  for (attempt in 1:6) {
    o <- fit_nn_once(fam, X, y, best$H, best$lam, R_FIN, init)
    if (is.null(o)) next
    s2 <- if (fam == "gaussian") mean((y - nn_pred(fam, o$par, X, best$H)$mu)^2) else 1
    pr <- mk_pred(o$par, s2)
    if (all(is.finite(nll_vec(fam, y, pr(X))))) {
      fin <- list(pr = pr, df = length(o$par) - (fam == "ordinal") + (fam == "gaussian"),
                  H = best$H, lam = best$lam, attempts = attempt)
      break
    }
  }
  if (is.null(fin)) stop("NN fit had a non-finite likelihood in all 6 attempts")
  fin
}

fit_nn_multi <- function(X, y, init) {
  n <- nrow(X); iv <- sample.int(n, round(0.25 * n)); itr <- setdiff(seq_len(n), iv); Y <- class.ind(y)
  fit1 <- function(Xs, Ys, H, dec, R) {
    b <- NULL
    for (r in 1:R) {
      m <- nnet(Xs, Ys, size = H, skip = TRUE, softmax = TRUE, decay = dec,
                maxit = 400, MaxNWts = 5000, trace = FALSE, reltol = 1e-9)
      if (is.null(b) || m$value < b$value) b <- m
    }
    b
  }
  best <- list(v = Inf)
  for (H in H_GRID) for (lam in LAM_GRID) {
    m <- fit1(X[itr, , drop = FALSE], Y[itr, ], H, lam * length(itr) / 2, R_SEL)
    v <- mean(-log(pmax(predict(m, X[iv, , drop = FALSE], type = "raw")[cbind(seq_along(iv), y[iv])], 1e-12)))
    if (v < best$v) best <- list(v = v, H = H, lam = lam)
  }
  m <- fit1(X, Y, best$H, best$lam * n / 2, R_FIN)
  list(pr = function(Xn) list(P = predict(m, Xn, type = "raw")), df = length(m$wts), H = best$H, lam = best$lam)
}

# --------------------------------- driver -----------------------------------
run_rep <- function(fam, dgp, n, rep) {
  seed <- 1e6 * match(fam, FAMS) + 1e5 * dgp + 1e3 * (n / 100) + rep
  set.seed(seed)
  Xtr <- matrix(runif(n * P, -1, 1), n, P, dimnames = list(NULL, paste0("x", 1:P)))
  Xte <- matrix(runif(NTEST * P, -1, 1), NTEST, P, dimnames = list(NULL, paste0("x", 1:P)))
  dtr <- draw(fam, dgp, Xtr); dte <- draw(fam, dgp, Xte); ytr <- dtr$y; yte <- dte$y
  orc <- mean(nll_vec(fam, yte, oracle_pr(fam, dte$tr)))
  rows <- list()
  add <- function(model, fit, t) {
    if (is.null(fit)) {
      rows[[length(rows) + 1]] <<- data.frame(
        family = fam, dgp = dgp, n = n, rep = rep, model = model,
        test_nll = NA, oracle_nll = orc, excess = NA, train_nll = NA, df = NA,
        aic = NA, bic = NA, cal_err = NA, acc = NA, auc = NA, conf = NA,
        H = NA, lambda = NA, time_s = t
      )
      return()
    }
    pte <- fit$pr(Xte); ptr <- fit$pr(Xtr)
    if (fam %in% c("binary", "ordinal", "multinom")) {
      K <- c(binary = 2, ordinal = 4, multinom = 3)[[fam]]
      cls <- if (fam == "binary") as.integer(pte$mu > 0.5) + 1L else max.col(pte$P, ties.method = "first")
      yy <- if (fam == "binary") yte + 1L else yte
      tab <- table(factor(yy, levels = 1:K), factor(cls, levels = 1:K))
      conf <- paste(as.vector(t(tab)), collapse = ";")
      acc <- mean(cls == yy)
      auc <- if (fam == "binary") {
        rk <- rank(pte$mu); n1 <- sum(yte == 1)
        (sum(rk[yte == 1]) - n1 * (n1 + 1) / 2) / (n1 * (length(yte) - n1))
      } else NA_real_
    } else {
      conf <- NA_character_; acc <- NA_real_; auc <- NA_real_
    }
    tnll <- mean(nll_vec(fam, yte, pte)); trn <- sum(nll_vec(fam, ytr, ptr))
    rows[[length(rows) + 1]] <<- data.frame(
      family = fam, dgp = dgp, n = n, rep = rep, model = model,
      test_nll = tnll, oracle_nll = orc, excess = tnll - orc,
      train_nll = trn / n, df = fit$df,
      aic = 2 * trn + 2 * fit$df, bic = 2 * trn + log(n) * fit$df,
      cal_err = cal_err(fam, yte, pte), acc = acc, auc = auc, conf = conf,
      H = if (is.null(fit$H)) NA else fit$H,
      lambda = if (is.null(fit$lam)) NA else fit$lam,
      time_s = t
    )
  }
  tm <- function(expr) {
    t0 <- proc.time()[3]
    r <- tryCatch(suppressWarnings(expr), error = function(e) {
      message("FAIL ", fam, " ", conditionMessage(e)); NULL
    })
    list(r = r, t = proc.time()[3] - t0)
  }
  g <- tm(fit_glm(fam, Xtr, ytr)); add("GLM", g$r, g$t)
  a <- tm(fit_gam(fam, Xtr, ytr)); add("GAM", a$r, a$t)
  nn <- tm(if (fam == "multinom") fit_nn_multi(Xtr, ytr, g$r$init) else fit_nn(fam, Xtr, ytr, g$r$init))
  add("GLM-NN", nn$r, nn$t)
  do.call(rbind, rows)
}

run_gradcheck <- function() {
  set.seed(5)
  X <- matrix(runif(300 * P, -1, 1), 300, P)
  for (fam in c("binary", "gaussian", "poisson", "nb", "gamma", "ordinal")) {
    dg <- draw(fam, 3, X); y <- dg$y; H <- 3; ne <- ne_of(fam); p <- P
    th <- nn_init(fam, X, y, H, 2, NULL) + rnorm(1 + p + 2 * H + p * H + ne, 0, 0.05)
    ob <- nn_make(fam, X, y, H, 1e-3)
    g <- ob$gr(th)
    gn <- sapply(seq_along(th), function(i) {
      e <- rep(0, length(th)); e[i] <- 1e-6
      (ob$fn(th + e) - ob$fn(th - e)) / (2e-6)
    })
    if (fam == "ordinal") gn[1] <- 0
    cat(sprintf("%-9s max|analytic-numeric| = %.2e (max|g|=%.2e)\n", fam, max(abs(g - gn)), max(abs(gn))))
  }
}

run_driver <- function(n, reps, budget, out, fams_run = FAMS) {
  out_dir <- dirname(out)
  if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
  writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
  t0 <- proc.time()[3]
  done <- if (file.exists(out)) {
    d <- read.csv(out)
    unique(paste(d$family, d$dgp, d$n, d$rep))
  } else character(0)
  n_new <- 0
  for (rep in 1:reps) for (dgp in 1:3) for (fam in fams_run) {
    key <- paste(fam, dgp, n, rep)
    if (key %in% done) next
    if (proc.time()[3] - t0 > budget) {
      cat("budget reached; new cells:", n_new, "\n")
      return(invisible(n_new))
    }
    r <- run_rep(fam, dgp, n, rep)
    write.table(r, out, sep = ",", row.names = FALSE,
                col.names = !file.exists(out), append = file.exists(out))
    n_new <- n_new + 1
  }
  cat("ALL DONE; new cells:", n_new, "\n")
  invisible(n_new)
}

if (sys.nframe() == 0) {
  args <- commandArgs(TRUE)
  mode <- if (length(args) >= 1) args[1] else "help"
  if (mode == "gradcheck") {
    run_gradcheck()
  } else if (mode == "driver") {
    run_driver(as.integer(args[2]), as.integer(args[3]), as.numeric(args[4]), args[5])
  } else if (mode == "cell") {
    fam <- args[2]; dgp <- as.integer(args[3]); n <- as.integer(args[4])
    for (rep in as.integer(args[5]):as.integer(args[6])) {
      r <- run_rep(fam, dgp, n, rep)
      write.table(r, args[7], sep = ",", row.names = FALSE,
                  col.names = !file.exists(args[7]), append = file.exists(args[7]))
    }
  } else if (mode == "reproduce") {
    res_dir <- if (length(args) >= 2) args[2] else DEFAULT_OUT_DIR
    dir.create(res_dir, showWarnings = FALSE, recursive = TRUE)
    run_gradcheck()
    run_driver(1000L, 40L, 1e6, file.path(res_dir, "sim_n1000.csv"))
    run_driver(250L,  30L, 1e6, file.path(res_dir, "sim_n250.csv"))
  } else {
    cat("Usage:\n",
        "  Rscript reproduce_sim_all.R reproduce [results_dir]\n",
        "  Rscript reproduce_sim_all.R driver <n> <reps> <budget_seconds> <out.csv>\n",
        "  Rscript reproduce_sim_all.R gradcheck\n",
        "  Rscript reproduce_sim_all.R cell <family> <dgp> <n> <rep_from> <rep_to> <out.csv>\n", sep = "")
  }
}
