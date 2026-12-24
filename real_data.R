source("functions.R")

prepare_pbc <- function() {
    raw <- survival::pbcseq
    raw <- raw[order(raw$id, raw$day), ]
    base <- raw[!duplicated(raw$id), ]
    stopifnot(nrow(base) == 312L, all(base$day == 0))
    follow <- raw[raw$day >= 320 & raw$day <= 410 & is.finite(raw$bili) & raw$bili > 0, ]
    follow <- follow[order(follow$id, abs(follow$day - 365), follow$day), ]
    follow <- follow[!duplicated(follow$id), c("id", "day", "bili")]
    names(follow)[2:3] <- c("followup_day", "bili_followup")
    base <- base[c("id", "trt", "age", "sex", "bili", "albumin", "edema", "chol")]
    patients <- merge(base, follow, by = "id", sort = TRUE)
    safe_log <- function(x) {
        ans <- rep(NA_real_, length(x))
        ok <- is.finite(x) & x > 0
        ans[ok] <- log(x[ok])
        ans
    }
    d <- data.frame(Y = safe_log(patients$bili_followup), A = as.integer(patients$trt == 1), X = patients$age, 
        W1 = as.integer(patients$sex == "f"), W2 = safe_log(patients$bili), W3 = safe_log(patients$albumin), 
        W4 = patients$edema, W5 = safe_log(patients$chol))
    keep <- complete.cases(d) & apply(d, 1L, function(x) all(is.finite(x)))
    d <- d[keep, ]
    patients <- patients[keep, ]
    stopifnot(nrow(d) == 198L, sum(d$A) == 91L, sum(d$A == 0) == 107L)
    baseline <- data.frame(A = d$A, Age = d$X, Sex = factor(patients$sex), Bilirubin = patients$bili, 
        Albumin = patients$albumin, Cholesterol = patients$chol, Edema = factor(patients$edema), Followup_bilirubin = patients$bili_followup)
    list(data = d, ids = patients$id, followup_day = patients$followup_day, baseline = baseline)
}

prepare_actg <- function(path) {
    raw <- read.table(path, header = TRUE)
    z <- raw[raw$arms %in% c(1, 2), ]
    d <- data.frame(Y = z$cd420, A = as.integer(z$arms == 2), X = z$age, W1 = z$cd40, W2 = z$wtkg, W3 = z$symptom, 
        W4 = z$gender)
    keep <- complete.cases(d)
    d <- d[keep, ]
    z <- z[keep, ]
    stopifnot(nrow(d) == 1046L, sum(d$A) == 524L)
    baseline <- data.frame(A = d$A, Age = d$X, CD4 = d$W1, Weight = d$W2, Symptomatic = factor(d$W3), 
        Gender = factor(d$W4), Week20_CD4 = d$Y)
    list(data = d, ids = z$pidnum, baseline = baseline)
}

prepare_taiwan <- function(path) {
    raw <- read.csv(path, check.names = FALSE, encoding = "UTF-8")
    names(raw)[1L] <- "gender"
    stopifnot(nrow(raw) == 2341L)
    covariates <- c("age", "gender", "Baseline ALT", "Baseline AST", "baseline logPVL", "HBsAg", "Anti-HCV", 
        "OI", "TDF", "Kivexa", "Risk factor")
    fields <- c("W4 ALT", "baseline CD4", setdiff(covariates, "Risk factor"))
    for (nm in fields) raw[[nm]] <- suppressWarnings(as.numeric(raw[[nm]]))
    raw[["Risk factor"]] <- factor(raw[["Risk factor"]])
    raw$A <- as.integer(raw$group == 1)
    keep <- raw$age >= 20 & raw$group %in% c(1, 2) & complete.cases(raw[c("A", fields, "Risk factor")])
    index <- which(keep)
    z <- raw[index, ]
    stopifnot(all(z$TDF + z$combivir + z$Kivexa == 1))
    d <- data.frame(Y = z[["W4 ALT"]], X = z[["baseline CD4"]], A = z$A)
    for (j in seq_along(covariates)) d[[paste0("W", j)]] <- z[[covariates[j]]]
    stopifnot(nrow(d) == 899L, sum(d$A) == 259L, all(d$Y > 0), all(d$X >= 0))
    baseline <- cbind(A = d$A, CD4 = d$X, z[covariates], Week4_ALT = d$Y)
    for (nm in c("gender", "HBsAg", "Anti-HCV", "OI", "TDF", "Kivexa")) baseline[[nm]] <- factor(baseline[[nm]])
    list(data = d, ids = index, baseline = baseline)
}

run_real_data <- function(input_dir = "data", out_dir = "results/real_data") {
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    spec <- data.frame(dataset = c("PBC", "Taiwan", "ACTG175"), n = c(198L, 899L, 1046L), treated = c(91L, 
        259L, 524L), seed = c(20261121L, 20261135L, 20261122L))
    B <- 1000L
    baseline_table <- function(x) {
        rows <- lapply(setdiff(names(x), "A"), function(name) {
            column <- x[[name]]
            if (is.factor(column)) {
                lev <- levels(column)
                tab <- data.frame(variable = name, level = lev)
                for (arm in 0:1) {
                  z <- column[x$A == arm]
                  count <- as.numeric(table(factor(z, levels = lev)))
                  tab[[paste0("A", arm)]] <- sprintf("%d (%.1f)", count, 100 * count/length(z))
                }
                tab
            }
            else {
                tab <- data.frame(variable = name, level = "mean (SD)")
                for (arm in 0:1) {
                  z <- column[x$A == arm]
                  tab[[paste0("A", arm)]] <- sprintf("%.2f (%.2f)", mean(z), sd(z))
                }
                tab
            }
        })
        do.call(rbind, rows)
    }
    results <- vector("list", nrow(spec))
    for (i in seq_len(nrow(spec))) {
        item <- spec[i, ]
        input <- readRDS(file.path(input_dir, paste0(item$dataset, ".rds")))
        z <- input$data
        stopifnot(nrow(z) == item$n, sum(z$A) == item$treated)
        d <- clinical_design(z)
        e <- drop(qr.resid(d$q, z$Y))
        set.seed(item$seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
        u <- t(matrix(rnorm(d$n * B), d$n))
        test <- drt(d, e, u, fast = FALSE)
        fit <- profile_fit(z, d)
        ans <- data.frame(dataset = item$dataset, n = d$n, treated = sum(z$A), control = sum(z$A == 0), 
            bootstrap_reps = B, seed = item$seed, DRT_statistic = test$stat, DRT_p = test$p, profile_delta = fit$delta, 
            beta_hat = unname(fit$coefficients["A"]), tau_hat = unname(fit$coefficients["kink"]))
        results[[i]] <- ans
        saveRDS(list(input = input, profile = fit, test = test), file.path(out_dir, paste0(item$dataset, 
            "_analysis.rds")))
        write.csv(data.frame(term = names(fit$coefficients), estimate = unname(fit$coefficients)), file.path(out_dir, 
            paste0(item$dataset, "_coefficients.csv")), row.names = FALSE)
        write.csv(baseline_table(input$baseline), file.path(out_dir, paste0(item$dataset, "_baseline.csv")), 
            row.names = FALSE)
        print(ans, row.names = FALSE)
    }
    write.csv(do.call(rbind, results), file.path(out_dir, "summary.csv"), row.names = FALSE)
}

plot_real_data <- function(input_dir = "results/real_data", out_dir = "figures/real_data") {
    suppressPackageStartupMessages(library(ggplot2))
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    spec <- list(list(name = "PBC", groups = c("Placebo", "D-penicillamine"), xlab = "Age at enrollment (years)", 
        ylab = "Log(serum bilirubin)", xlim = NULL, ylim = NULL, points = 250L, file = "PBC"), list(name = "Taiwan", 
        groups = c("EFV-containing regimen", "NVP-containing regimen"), xlab = expression("Pretreatment CD4 count (cells/" * 
            mu * "L)"), ylab = "Week-4 ALT (U/L)", xlim = c(0, 700), ylim = c(0, 200), points = 160L, 
        file = "Taiwan"), list(name = "ACTG175", groups = c("ZDV + ddI", "ZDV + ddC"), xlab = "Age at enrollment (years)", 
        ylab = expression("Week-20 CD4 count (cells/" * mu * "L)"), xlim = NULL, ylim = NULL, points = 160L, 
        file = "ACTG"))
    for (app in spec) {
        saved <- readRDS(file.path(input_dir, paste0(app$name, "_analysis.rds")))
        d <- saved$input$data
        threshold <- saved$profile$delta
        base <- model.matrix(reformulate(c("X", "A", grep("^W[0-9]+$", names(d), value = TRUE))), d)
        b <- saved$profile$coefficients
        curves <- do.call(rbind, lapply(0:1, function(arm) {
            limits <- range(d$X[d$A == arm])
            if (!is.null(app$xlim)) 
                limits <- c(max(limits[1L], app$xlim[1L]), min(limits[2L], app$xlim[2L]))
            x <- sort(unique(c(seq(limits[1L], limits[2L], length.out = app$points), threshold)))
            means <- matrix(colMeans(base), nrow = length(x), ncol = ncol(base), byrow = TRUE, dimnames = list(NULL, 
                colnames(base)))
            means[, "X"] <- x
            means[, "A"] <- arm
            data.frame(X = x, Y = drop(cbind(means, kink = arm * pmax(x - threshold, 0)) %*% b), A = arm)
        }))
        d$Group <- factor(d$A, levels = 0:1, labels = app$groups)
        curves$Group <- factor(curves$A, levels = 0:1, labels = app$groups)
        p <- ggplot(d, aes(X, Y, color = Group)) + geom_vline(xintercept = threshold, linetype = if (app$name == 
            "PBC") 
            "solid"
        else "dashed", color = "#4D4D4D", linewidth = 0.45) + geom_point(size = 1.15, alpha = 0.26)
        if (app$name == "PBC") {
            p <- p + geom_line(data = curves, linetype = "solid", linewidth = 0.95)
        }
        else {
            p <- p + geom_line(data = curves, aes(linetype = Group), linewidth = 0.95) + scale_linetype_manual(values = c("solid", 
                "longdash"))
        }
        p <- p + scale_color_manual(values = c("#28769C", "#B64E1D")) + labs(x = app$xlab, y = app$ylab, 
            color = NULL, linetype = NULL) + theme_classic(base_size = 12) + theme(legend.position = "bottom", 
            legend.key.width = grid::unit(2.6, "lines"), plot.margin = margin(10, 13, 6, 11))
        if (app$name != "PBC") 
            p <- p + coord_cartesian(xlim = app$xlim, ylim = app$ylim, expand = is.null(app$xlim))
        ggsave(file.path(out_dir, paste0(app$file, ".pdf")), p, device = grDevices::cairo_pdf, width = 7.2, 
            height = 4.8)
        ggsave(file.path(out_dir, paste0(app$file, ".eps")), p, device = grDevices::cairo_ps, onefile = FALSE, 
            fallback_resolution = 600, width = 7.2, height = 4.8)
        write.csv(curves, file.path(out_dir, paste0(app$file, "_curves.csv")), row.names = FALSE)
    }
}

run_applications <- function(actg_file, taiwan_file, directory = "results/real_data") {
    stopifnot(file.exists(actg_file), file.exists(taiwan_file))
    input_dir <- file.path(directory, "inputs")
    dir.create(input_dir, recursive = TRUE, showWarnings = FALSE)
    inputs <- list(PBC = prepare_pbc(), Taiwan = prepare_taiwan(taiwan_file), ACTG175 = prepare_actg(actg_file))
    for (name in names(inputs)) saveRDS(inputs[[name]], file.path(input_dir, paste0(name, ".rds")))
    run_real_data(input_dir, directory)
    plot_real_data(directory, file.path(directory, "figures"))
}

if (sys.nframe() == 0L) {
    args <- commandArgs(trailingOnly = TRUE)
    if (length(args) < 2L || length(args) > 3L) 
        stop("Usage: Rscript real_data.R ACTG175_TXT TAIWAN_CSV [OUTPUT_DIR]")
    run_applications(args[1L], args[2L], if (length(args) == 3L) 
        args[3L]
    else "results/real_data")
}

