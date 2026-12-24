dll <- paste0("kink_boot", .Platform$dynlib.ext)

native <- file.exists(dll) && Sys.getenv("KINK_PURE_R", "0") != "1"

if (native) {
    if (!is.loaded("hinge_boot", PACKAGE = "kink_boot")) 
        dyn.load(normalizePath(dll))
    stopifnot(is.loaded("hinge_boot", PACKAGE = "kink_boot"))
}

scan_boot <- function(d, u, f, z, coeff, scale, fast) {
    if (fast) {
        b <- .Call("hinge_boot", d$x, d$ord, d$grid, u, f, z, coeff, scale, PACKAGE = "kink_boot")
    }
    else {
        v <- sweep(d$H * f - z %*% coeff, 2L, scale, "*")
        b <- apply(abs(u %*% v), 1L, max)
    }
    stopifnot(length(b) == nrow(u), all(is.finite(b)), all(b >= 0))
    b
}

make_design <- function(x, a, w1, w2) {
    n <- length(x)
    D <- cbind(1, X = x, A = a, W1 = w1, W2 = w2)
    q <- qr(D)
    stopifnot(q$rank == 5L)
    Q <- qr.Q(q)
    grid <- threshold_grid(x)
    H <- pmax(outer(x, grid, "-"), 0)
    G <- H * a
    V <- D[, -3L]
    prop <- glm.fit(V, a, family = binomial())
    stopifnot(prop$converged, prop$rank == ncol(V), all(is.finite(prop$coefficients)))
    pi <- prop$fitted.values
    w <- pi * (1 - pi)
    vx <- solve(crossprod(V, V * w))
    vscore <- V * (a - pi)
    raw <- H * (a * (a - pi))
    ck <- solve(crossprod(D), crossprod(D, raw))
    list(x = x, a = a, n = n, D = D, q = q, Q = Q, V = V, vx = vx, vscore = vscore, pi = pi, H = H, G = G, 
        grid = grid, ord = order(x, decreasing = TRUE), ck = ck, raw = raw, adjusted = raw - D %*% ck)
}

drt <- function(d, e, u, fast = native) {
    n <- d$n
    a <- d$a
    z <- d$D * e
    cf <- d$ck
    infl <- d$adjusted * e
    if (!is.null(d$vx)) {
        cp <- d$vx %*% crossprod(d$V, d$H * (a * e * d$pi * (1 - d$pi)))
        infl <- infl - d$vscore %*% cp
        z <- cbind(z, d$vscore)
        cf <- rbind(cf, cp)
    }
    ss <- colSums(infl^2)
    sc <- ifelse(ss/n > 1e-10, 1/sqrt(ss), 0)
    dr <- max(abs(colSums(d$raw * e)) * sc)
    bd <- scan_boot(d, u, a * (a - d$pi) * e, z, cf, sc, fast)
    stopifnot(is.finite(dr), any(sc > 0))
    list(stat = dr^2, boot = bd^2, p = mean(bd > dr))
}

lst_original <- function(d, e, w, fast = native) {
    residual_G <- qr.resid(d$q, d$G)
    coeff <- qr.coef(d$q, d$G)
    vv <- colSums(residual_G^2)
    scale <- ifelse(vv > 1e-10, 1/sqrt(vv), 0)
    V <- sweep(residual_G, 2L, scale, "*")
    rss0 <- sum(e^2)
    gain <- drop(crossprod(V, e))^2
    stopifnot(rss0 > max(gain), any(scale > 0))
    j <- which.max(gain)
    stat <- d$n * gain[j]/(rss0 - gain[j])
    Ew <- t(w) * e
    if (fast) {
        maxgain <- .Call("hinge_boot", d$x, d$ord, d$grid, w, d$a * e, d$D * e, coeff, scale, PACKAGE = "kink_boot")^2
        rss0b <- colSums(Ew^2) - colSums(crossprod(d$Q, Ew)^2)
    }
    else {
        Eb <- qr.resid(d$q, Ew)
        maxgain <- apply(crossprod(V, Eb)^2, 2L, max)
        rss0b <- colSums(Eb^2)
    }
    stopifnot(all(rss0b > maxgain))
    boot <- d$n * maxgain/(rss0b - maxgain)
    list(stat = stat, boot = boot, p = mean(boot > stat), delta_hat = d$grid[j], inactive = sum(scale == 
        0))
}

mkqr <- function(d, y, r, fast = native) {
    n <- d$n
    a <- d$a
    X <- d$D
    bandwidth <- n^(-1/3) * qnorm(0.975)^(2/3) * ((3/2 * dnorm(0)^2))^(1/3)
    warned <- FALSE
    get_fit <- function(level) {
        withCallingHandlers(quantreg::rq.fit(X, y, level, method = "br"), warning = function(w) {
            if (!grepl("Solution may be nonunique", conditionMessage(w), fixed = TRUE)) 
                stop(conditionMessage(w))
            warned <<- TRUE
            invokeRestart("muffleWarning")
        })
    }
    fit <- get_fit(0.5)
    upper <- drop(get_fit(0.5 + bandwidth)$fitted.values)
    lower <- drop(get_fit(0.5 - bandwidth)$fitted.values)
    dens <- pmax(0, 2 * bandwidth/((upper - lower) - .Machine$double.eps^(2/3)))
    stopifnot(all(is.finite(dens)), any(dens > 0))
    cm <- solve(crossprod(X, X * dens), crossprod(X, d$G * dens))
    signs <- 0.5 - (drop(fit$residuals) < 0)
    mk <- max(abs(colSums(d$G * signs)))/sqrt(n)
    bm <- scan_boot(d, r, a, X, cm, rep(1/sqrt(n), length(d$grid)), fast)
    stopifnot(is.finite(mk))
    list(stat = mk, boot = bm, p = mean(bm > mk), warn = warned)
}

evaluate <- function(z, B = 1000L, fast = native) {
    d <- make_design(z$X, z$A, z$W1, z$W2)
    n <- d$n
    e <- drop(qr.resid(d$q, z$Y))
    u <- t(matrix(rnorm(n * B), n))
    w <- t(matrix(rnorm(n * B), n))
    r <- t(matrix(rbinom(n * B, 1, 0.5) - 0.5, n))
    dr <- drt(d, e, u, fast)
    ls <- lst_original(d, e, w, fast)
    mq <- mkqr(d, z$Y, r, fast)
    c(DRT = dr$p, LST_original = ls$p, MKQR = mq$p, dr_stat = dr$stat, lst_original_stat = ls$stat, mk_stat = mq$stat, 
        warn = as.numeric(mq$warn), inactive_original = ls$inactive, treated = mean(z$A), extreme = mean(z$prob < 
            0.05 | z$prob > 0.95))
}

clinical_matrices <- function(data) {
    clinical <- grep("^W[0-9]+$", names(data), value = TRUE)
    stopifnot(length(clinical) > 0, all(complete.cases(data)), all(data$A %in% 0:1), all(is.finite(data$Y)), 
        all(is.finite(data$X)))
    D <- stats::model.matrix(reformulate(c("X", "A", clinical)), data)
    V <- stats::model.matrix(reformulate(c("X", clinical)), data)
    stopifnot(all(is.finite(D)), all(is.finite(V)), qr(D)$rank == ncol(D), qr(V)$rank == ncol(V), all(D[, 
        "A"] == data$A))
    list(D = D, V = V)
}

clinical_design <- function(data) {
    n <- nrow(data)
    x <- as.numeric(data$X)
    a <- as.numeric(data$A)
    mat <- clinical_matrices(data)
    D <- mat$D
    V <- mat$V
    q <- qr(D)
    Q <- qr.Q(q)
    grid <- unique(quantile(x, seq(0.05, 0.95, length.out = 100L), names = FALSE, type = 7L))
    H <- pmax(outer(x, grid, "-"), 0)
    G <- H * a
    prop <- glm.fit(V, a, family = binomial())
    stopifnot(prop$converged, prop$rank == ncol(V), all(is.finite(prop$coefficients)))
    pi <- prop$fitted.values
    vx <- solve(crossprod(V, V * (pi * (1 - pi))))
    vscore <- V * (a - pi)
    raw <- H * (a * (a - pi))
    ck <- solve(crossprod(D), crossprod(D, raw))
    list(x = x, a = a, n = n, D = D, q = q, Q = Q, V = V, vx = vx, vscore = vscore, pi = pi, H = H, G = G, 
        grid = grid, ord = order(x, decreasing = TRUE), ck = ck, raw = raw, adjusted = raw - D %*% ck, 
        prop = prop)
}

profile_fit <- function(data, d) {
    fits <- lapply(seq_along(d$grid), function(j) {
        Z <- cbind(d$D, kink = d$G[, j])
        fit <- lm.fit(Z, data$Y)
        list(coefficients = fit$coefficients, rss = if (fit$rank == ncol(Z)) sum(fit$residuals^2) else Inf)
    })
    rss <- vapply(fits, function(x) x$rss, numeric(1))
    j <- which.min(rss)
    stopifnot(length(j) == 1L, is.finite(rss[j]))
    list(delta = d$grid[j], coefficients = fits[[j]]$coefficients, rss = rss[j], index = j)
}

tail_sums <- function(x) c(rev(cumsum(rev(x))), 0)

profile_least_squares <- function(data, grid) {
    adjustment <- with(data, cbind(1, X, W1, W2, A))
    decomposition <- qr(adjustment)
    if (decomposition$rank != ncol(adjustment)) 
        stop("Rank-deficient adjustment model.")
    residuals <- qr.resid(decomposition, data$Y)
    basis <- qr.Q(decomposition)
    treated <- which(data$A == 1)
    treated <- treated[order(data$X[treated])]
    x <- data$X[treated]
    start <- findInterval(grid, x) + 1L
    count <- length(x) + 1L - start
    x_sum <- tail_sums(x)[start]
    z_squared <- tail_sums(x^2)[start] - 2 * grid * x_sum + grid^2 * count
    r <- residuals[treated]
    z_residual <- tail_sums(x * r)[start] - grid * tail_sums(r)[start]
    z_basis <- vapply(seq_len(ncol(basis)), function(j) {
        column <- basis[treated, j]
        tail_sums(x * column)[start] - grid * tail_sums(column)[start]
    }, numeric(length(grid)))
    residualized_norm <- z_squared - rowSums(z_basis^2)
    informative <- residualized_norm > 1e-10 * pmax(1, z_squared)
    if (!any(informative)) 
        stop("No informative threshold in the profile.")
    base_rss <- sum(residuals^2)
    gain <- numeric(length(grid))
    gain[informative] <- z_residual[informative]^2/residualized_norm[informative]
    rss <- base_rss - gain
    best <- which.max(ifelse(informative, gain, -Inf))
    list(delta = grid[best], rss = rss, informative = informative)
}

