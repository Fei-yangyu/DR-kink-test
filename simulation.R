source("functions.R")

cfg <- list(version = "drt_keepA_derivative_allfit_twoLST_q05_v1", seed = 20261215L, beta = 1, B = 1000L, 
    alpha = 0.05, n = c(300L, 500L), tau = (0:8)/5, chunks = 10L, per_chunk = 100L, deltas = list(uniform = c(-0.3, 
        0, 0.3), normal = c(-0.385, 0, 0.385)), probs = seq(0.05, 0.95, length.out = 100L))

base_labels <- c(linear = "BI", quadratic = "BII", nonlinear = "BIII")

tasks <- expand.grid(scenario = names(base_labels), noise_level = c("low", "medium"), randomized = c(TRUE, 
    FALSE), x_dist = names(cfg$deltas), chunk_id = seq_len(cfg$chunks), KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)

tasks$task_id <- seq_len(nrow(tasks))

tasks$assignment <- ifelse(tasks$randomized, "PI", "PII")

tasks$baseline <- unname(base_labels[tasks$scenario])

tasks$sigma <- ifelse(tasks$noise_level == "low", 0.5, 1)

blocks <- expand.grid(tau = cfg$tau, slot = 1:3, n = cfg$n, KEEP.OUT.ATTRS = FALSE)

blocks$block_id <- seq_len(nrow(blocks))

true_delta <- function(task, block) {
    ifelse(block$tau == 0, NA_real_, cfg$deltas[[task$x_dist]][block$slot])
}

threshold_grid <- function(x) unique(quantile(x, cfg$probs, names = FALSE, type = 7L))

RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")

set.seed(cfg$seed)

task_seed <- vector("list", nrow(tasks))

task_seed[[1L]] <- .Random.seed

for (i in 2:nrow(tasks)) task_seed[[i]] <- parallel::nextRNGStream(task_seed[[i - 1L]])

dataset_seeds <- function(id) {
    s <- vector("list", nrow(blocks) * cfg$per_chunk)
    s[[1L]] <- task_seed[[id]]
    for (j in 2:length(s)) s[[j]] <- parallel::nextRNGSubStream(s[[j - 1L]])
    s
}

block_indices <- function(b) (b - 1L) * cfg$per_chunk + seq_len(cfg$per_chunk)

draw_sample <- function(task, block, seed) {
    assign(".Random.seed", seed, envir = .GlobalEnv)
    n <- block$n
    x <- if (task$x_dist == "normal") 
        qnorm(runif(n))
    else runif(n, -1, 1)
    w1 <- rbinom(n, 1, 0.5)
    w2 <- rnorm(n)
    prob <- if (task$randomized) 
        rep(0.5, n)
    else plogis(-0.2 - 0.75 * x + 0.5 * w1)
    a <- as.numeric(runif(n) < prob)
    noise <- rnorm(n)
    bi <- 1 + x + 0.5 * w1 - 0.5 * w2
    mu <- switch(task$scenario, linear = bi, quadratic = bi + 1.5 * w1^2 - 0.5 * w2^2, nonlinear = 1 + 
        x + sin(2 * (w1 - w2)), stop("Unknown baseline"))
    delta <- true_delta(task, block)
    signal <- if (block$tau == 0) 
        0
    else block$tau * a * pmax(x - delta, 0)
    y <- mu + cfg$beta * a + signal + task$sigma * noise
    list(X = x, W1 = w1, W2 = w2, A = a, Y = y, prob = prob)
}

methods_used <- c("DRT", "LST_original", "MKQR")

field_names <- c(methods_used, "dr_stat", "lst_original_stat", "mk_stat", "warn", "inactive_original", 
    "treated", "extreme")

source_files <- c("functions.R", "simulation.R", "kink_boot.c")

hash <- tools::md5sum(source_files)

stopifnot(!anyNA(hash))

result_path <- function(id, directory = "results/simulation") file.path(directory, sprintf("task%04d.rds", 
    id))

checkpoint_path <- function(id, directory = "results/simulation") file.path(directory, sprintf("checkpoint%04d.rds", 
    id))

atomic_save <- function(object, path) {
    temp <- tempfile(tmpdir = dirname(path))
    saveRDS(object, temp, compress = FALSE)
    if (!file.rename(temp, path)) 
        stop("Could not publish file ", path)
}

validate_values <- function(x, expected) {
    stopifnot(is.matrix(x), nrow(x) == expected, identical(colnames(x), field_names), all(is.finite(x)), 
        all(x >= 0), all(x[, methods_used, drop = FALSE] <= 1), all(x[, "warn"] %in% c(0, 1)), all(x[, 
            c("inactive_original"), drop = FALSE] < length(cfg$probs)), all(x[, "treated"] <= 1), all(x[, 
            "extreme"] <= 1))
    counts <- x[, methods_used, drop = FALSE] * cfg$B
    stopifnot(max(abs(counts - round(counts))) < 1e-08)
    invisible(TRUE)
}

read_task <- function(id, complete = TRUE, directory = "results/simulation") {
    path <- if (complete) 
        result_path(id, directory)
    else checkpoint_path(id, directory)
    a <- readRDS(path)
    if (!identical(a$code, hash) || !identical(a$task, tasks[id, ]) || !identical(a$initial_seed, task_seed[[id]]) || 
        !identical(a$settings, cfg)) 
        stop("Incompatible design or source code in ", path)
    stopifnot(a$done %in% seq_len(nrow(blocks)))
    if (complete) 
        stopifnot(a$done == nrow(blocks))
    validate_values(a$data, a$done * cfg$per_chunk)
    a
}

write_result <- function(d, name, directory) {
    path <- file.path(directory, name)
    temp <- tempfile(tmpdir = directory)
    write.csv(d, temp, row.names = FALSE, na = "")
    if (!file.rename(temp, path)) 
        stop("Could not publish file ", path)
}

run_task <- function(id, directory = "results/simulation") {
    out_dir <- directory
    task <- tasks[id, ]
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    result <- result_path(id, directory)
    checkpoint <- checkpoint_path(id, directory)
    if (file.exists(result)) {
        invisible(read_task(id, directory = directory))
        cat("Already complete:", result, "\n")
        return(invisible(result))
    }
    cat(sprintf("Task %d/%d  %s-%s  X=%s  sigma=%.1f  chunk=%d  R=%s  quantreg=%s  native=%s\n", id, 
        nrow(tasks), task$assignment, task$baseline, task$x_dist, task$sigma, task$chunk_id, getRversion(), 
        packageVersion("quantreg"), native))
    versions <- c(R = as.character(getRversion()), quantreg = as.character(packageVersion("quantreg")))
    seeds <- dataset_seeds(id)
    res <- list(task = task, settings = cfg, initial_seed = task_seed[[id]], code = hash, versions = versions, 
        native = native, done = 0L, data = matrix(numeric(), 0L, length(field_names), dimnames = list(NULL, 
            field_names)))
    if (file.exists(checkpoint)) {
        res <- read_task(id, FALSE, directory)
        if (!identical(res$versions, versions) || !identical(res$native, native)) 
            stop("Restore the original R, quantreg and scan backend before resuming.")
        cat("Resuming after block", res$done, "\n")
    }
    for (b in which(blocks$block_id > res$done)) {
        block <- blocks[b, ]
        z <- t(vapply(block_indices(b), function(k) {
            tryCatch({
                sample_data <- draw_sample(task, block, seeds[[k]])
                a <- evaluate(sample_data, B = cfg$B)
                stopifnot(identical(names(a), field_names))
                a
            }, error = function(ex) stop(sprintf("task=%d block=%d dataset=%d: %s", id, b, k, conditionMessage(ex)), 
                call. = FALSE))
        }, setNames(numeric(length(field_names)), field_names)))
        validate_values(z, cfg$per_chunk)
        res$data <- rbind(res$data, z)
        res$done <- b
        if (b < nrow(blocks)) 
            atomic_save(res, checkpoint)
        cat(sprintf("%s  block %d/%d  n=%d  tau=%.1f  slot=%d  datasets=%d/%d\n", format(Sys.time(), 
            "%T"), b, nrow(blocks), block$n, block$tau, block$slot, nrow(res$data), length(seeds)))
        flush.console()
    }
    validate_values(res$data, length(seeds))
    atomic_save(res, result)
    invisible(read_task(id, directory = directory))
    if (file.exists(checkpoint)) 
        file.remove(checkpoint)
    cat("Completed:", result, "\n")
}

summarize_simulation <- function(directory = "results/simulation") {
    out_dir <- directory
    missing <- which(!file.exists(result_path(tasks$task_id, out_dir)))
    if (length(missing)) 
        stop("Missing simulation tasks: ", paste(missing, collapse = ","))
    reference <- read_task(1L, directory = out_dir)
    cell_ids <- with(blocks, paste(n, tau, ifelse(tau == 0, 0, slot), sep = "_"))
    groups <- split(blocks$block_id, cell_ids)
    base_task_ids <- which(tasks$chunk_id == 1L)
    mcse <- function(x) sd(x)/sqrt(length(x))
    summarize_setting <- function(i) {
        t0 <- tasks[i, ]
        ids <- which(tasks$scenario == t0$scenario & tasks$x_dist == t0$x_dist & tasks$noise_level == 
            t0$noise_level & tasks$randomized == t0$randomized)
        stopifnot(identical(tasks$chunk_id[ids], seq_len(cfg$chunks)))
        parts <- lapply(ids, function(id) {
            obj <- read_task(id, directory = out_dir)
            stopifnot(identical(obj$versions, reference$versions), identical(obj$native, reference$native))
            obj$data
        })
        do.call(rbind, lapply(groups, function(bb) {
            b <- blocks[bb[1L], ]
            rows <- unlist(lapply(bb, block_indices))
            x <- do.call(rbind, lapply(parts, function(a) a[rows, , drop = FALSE]))
            reject <- x[, methods_used, drop = FALSE] < cfg$alpha
            z <- data.frame(scenario = t0$scenario, noise_level = t0$noise_level, randomized = t0$randomized, 
                x_dist = t0$x_dist, n = b$n, tau = b$tau, delta_true = true_delta(t0, b), reps = nrow(x), 
                assignment = t0$assignment, baseline = t0$baseline, sigma = t0$sigma, bootstrap_reps = cfg$B, 
                beta = cfg$beta, alpha = cfg$alpha, quantile_level = 0.5, k = 1L, version = cfg$version)
            for (m in methods_used) {
                z[[paste0(m, "_rejections")]] <- sum(reject[, m])
                z[[paste0(m, "_rate")]] <- mean(reject[, m])
                z[[paste0(m, "_mcse")]] <- mcse(reject[, m])
            }
            z
        }))
    }
    d <- do.call(rbind, lapply(base_task_ids, summarize_setting))
    key <- c("scenario", "noise_level", "randomized", "x_dist", "n", "tau", "delta_true")
    d <- d[do.call(order, d[key]), ]
    rownames(d) <- NULL
    null <- d[d$tau == 0, ]
    alt <- d[d$tau > 0, ]
    stopifnot(nrow(d) == 1200L, nrow(null) == 48L, nrow(alt) == 1152L, !anyDuplicated(d[key]), all(null$reps == 
        3000L), all(alt$reps == 1000L))
    tab <- expand.grid(method = methods_used, baseline = unname(base_labels), assignment = c("PI", "PII"), 
        stringsAsFactors = FALSE, KEEP.OUT.ATTRS = FALSE)
    tab <- tab[c("assignment", "baseline", "method")]
    for (xd in c("uniform", "normal")) for (sig in c(0.5, 1)) for (nn in cfg$n) {
        u <- null[null$x_dist == xd & null$sigma == sig & null$n == nn, ]
        column <- sprintf("%s_sigma%.1f_n%d", xd, sig, nn)
        tab[[column]] <- vapply(seq_len(nrow(tab)), function(j) {
            hit <- which(u$assignment == tab$assignment[j] & u$baseline == tab$baseline[j])
            stopifnot(length(hit) == 1L)
            sprintf("%.3f", u[[paste0(tab$method[j], "_rate")]][hit])
        }, character(1))
    }
    stopifnot(nrow(tab) == 18L, !anyNA(tab))
    write_result(null, "type1_error.csv", out_dir)
    write_result(alt, "power.csv", out_dir)
    write_result(tab, "Table1.csv", out_dir)
    write_result(d, "summary.csv", out_dir)
    cat("Saved Table1.csv, type1_error.csv, power.csv and summary.csv.\n")
}

plot_power <- function(summary_file = "results/simulation/summary.csv", out = "figures/power") {
    suppressPackageStartupMessages(library(ggplot2))
    stopifnot(capabilities("cairo"))
    d <- read.csv(summary_file, stringsAsFactors = FALSE)
    dir.create(file.path(out, "png"), recursive = TRUE, showWarnings = FALSE)
    dir.create(file.path(out, "pdf"), recursive = TRUE, showWarnings = FALSE)
    scenarios <- c(linear = "BI", quadratic = "BII", nonlinear = "BIII")
    model_labels <- c("PI-BI", "PI-BII", "PI-BIII", "PII-BI", "PII-BII", "PII-BIII")
    thresholds <- list(uniform = c(-0.3, 0, 0.3), normal = c(-0.385, 0, 0.385))
    all_methods <- c("DRT", "LST_original", "MKQR")
    lst_method <- "LST_original"
    methods <- c("DRT", lst_method, "MKQR")
    method_labels <- c("DRT", "LST", "MKQR")
    method_colors <- setNames(c("#E41A1C", "#4DAF4A", "#377EB8"), methods)
    method_shapes <- setNames(c(16, 17, 15), methods)
    tau_values <- (1:8)/5
    keys <- c("scenario", "randomized", "n", "noise_level", "x_dist", "tau", "delta_true")
    stopifnot(all(c(keys, "version", paste0(all_methods, "_rate"), paste0(all_methods, "_rejections"), 
        "reps", "bootstrap_reps", "beta") %in% names(d)), all(d$version == "drt_keepA_derivative_allfit_twoLST_q05_v1"), 
        all(d$beta == 1), all(d$quantile_level == 0.5), all(d$k == 1L), all(d$bootstrap_reps == 1000L), 
        !anyDuplicated(d[keys]), setequal(d$scenario, names(scenarios)), setequal(d$randomized, c(TRUE, 
            FALSE)), setequal(d$n, c(300L, 500L)), setequal(d$noise_level, c("low", "medium")), setequal(d$x_dist, 
            names(thresholds)), setequal(d$tau, c(0, tau_values)), sum(d$tau == 0) == 48L, sum(d$tau > 
            0) == 1152L, all(is.na(d$delta_true[d$tau == 0])), all(d$reps[d$tau == 0] == 3000L), all(d$reps[d$tau > 
            0] == 1000L))
    for (method in all_methods) {
        rate <- d[[paste0(method, "_rate")]]
        number <- d[[paste0(method, "_rejections")]]
        stopifnot(all(is.finite(rate)), all(rate >= 0 & rate <= 1), max(abs(rate - number/d$reps)) < 
            1e-12)
    }
    d$Model_Combo <- factor(paste(ifelse(d$randomized, "PI", "PII"), scenarios[d$scenario], sep = "-"), 
        levels = model_labels)
    plots <- list()
    write_power_plot <- function(nn, noise, dist) {
        q <- d[d$n == nn & d$noise_level == noise & d$x_dist == dist, ]
        null <- q[q$tau == 0, ]
        positive <- q[q$tau > 0, ]
        delta_values <- thresholds[[dist]]
        stopifnot(nrow(null) == 6L, nrow(positive) == 144L, setequal(null$Model_Combo, model_labels), 
            setequal(positive$delta_true, delta_values))
        n_per_cell <- with(positive, table(Model_Combo, delta_true, tau))
        stopifnot(identical(dim(n_per_cell), c(6L, 3L, 8L)), all(n_per_cell == 1L))
        null_by_threshold <- do.call(rbind, lapply(delta_values, function(delta) {
            transform(null, delta_true = delta)
        }))
        plotted <- rbind(null_by_threshold, positive)
        plotted$Delta <- factor(paste0("<U+03B4> =  ", round(plotted$delta_true, 3)), levels = paste0("<U+03B4> =  ", 
            round(delta_values, 3)))
        power_df <- do.call(rbind, lapply(methods, function(method) {
            transform(plotted, Method = method, Power = plotted[[paste0(method, "_rate")]])
        }))
        power_df$Method <- factor(power_df$Method, levels = methods)
        stopifnot(nrow(power_df) == 486L, identical(levels(power_df$Method), methods), sum(grepl("^LST_", 
            levels(power_df$Method))) == 1L, all(with(power_df, table(Delta, Model_Combo, Method, tau)) == 
            1L))
        legend_title <- if (noise == "low") 
            "(a)"
        else "(b)"
        p_power <- ggplot(power_df, aes(x = tau, y = Power, color = Method, shape = Method)) + geom_hline(yintercept = 0.05, 
            linetype = "dashed", color = "black", linewidth = 0.5) + geom_line(linewidth = 0.5) + geom_point(size = 0.8) + 
            facet_grid(Delta ~ Model_Combo) + scale_color_manual(values = method_colors, breaks = methods, 
            labels = method_labels) + scale_shape_manual(values = method_shapes, breaks = methods, labels = method_labels) + 
            scale_x_continuous(breaks = c(0, 0.4, 0.8, 1.2, 1.6)) + labs(x = "<U+03C4>", y = "Power", 
            color = legend_title, shape = legend_title) + theme_bw(base_size = 14, base_family = "serif") + 
            theme(axis.title = element_text(size = 20), axis.text = element_text(size = 11), strip.text = element_text(size = 12, 
                face = "bold"), strip.background = element_rect(fill = "#f2f2f2"), legend.position = "bottom", 
                legend.title = element_text(size = 16), legend.text = element_text(size = 16), panel.grid.minor = element_blank())
        suffix <- sprintf("n%d_sigma%s_%s", nn, if (noise == "low") 
            "05"
        else "10", dist)
        stem <- paste0("Power_", suffix)
        plots[[stem]] <<- p_power
        ggsave(file.path(out, paste0(stem, ".eps")), plot = p_power, width = 14, height = 8, device = grDevices::cairo_ps, 
            onefile = FALSE)
        ggsave(file.path(out, "pdf", paste0(stem, ".pdf")), plot = p_power, width = 14, height = 8, device = grDevices::cairo_pdf)
        ggsave(file.path(out, "png", paste0(stem, ".png")), plot = p_power, width = 14, height = 8, dpi = 150, 
            type = "cairo")
        write.csv(power_df[c("Delta", "Model_Combo", "Method", "tau", "Power")], file.path(out, paste0(stem, 
            "_data.csv")), row.names = FALSE, fileEncoding = "UTF-8")
        cat("Saved", stem, "(EPS, PDF, PNG)\n")
    }
    for (nn in c(300, 500)) {
        for (noise in c("low", "medium")) {
            for (dist in c("uniform", "normal")) write_power_plot(nn, noise, dist)
        }
    }
    main_stems <- c("Power_n500_sigma05_normal", "Power_n500_sigma10_normal")
    stopifnot(all(main_stems %in% names(plots)), length(plots) == 8L)
    draw_main <- function() {
        grid::grid.newpage()
        grid::pushViewport(grid::viewport(layout = grid::grid.layout(2L, 1L)))
        for (i in seq_along(main_stems)) {
            print(plots[[main_stems[i]]], newpage = FALSE, vp = grid::viewport(layout.pos.row = i, layout.pos.col = 1L))
        }
        grid::popViewport()
    }
    grDevices::cairo_pdf(file.path(out, "Figure2_n500_normal.pdf"), width = 14, height = 16, family = "serif", 
        onefile = FALSE)
    draw_main()
    grDevices::dev.off()
    grDevices::png(file.path(out, "Figure2_n500_normal.png"), width = 14, height = 16, units = "in", 
        res = 160, type = "cairo", bg = "white")
    draw_main()
    grDevices::dev.off()
    all_stems <- c(main_stems, setdiff(names(plots), main_stems))
    grDevices::cairo_pdf(file.path(out, "Power_all.pdf"), width = 14, height = 8, family = "serif", onefile = TRUE)
    for (stem in all_stems) print(plots[[stem]])
    grDevices::dev.off()
    cat("Saved combined main figure and all-eight-panel PDF.\n")
}

if (sys.nframe() == 0L) {
    args <- commandArgs(trailingOnly = TRUE)
    if (!length(args)) 
        stop("Usage: Rscript simulation.R run|summarize|plot|all [ARGUMENTS]")
    if (grepl("^[1-9][0-9]*$", args[1L])) 
        args <- c("run", args)
    action <- args[1L]
    params <- args[-1L]
    if (action %in% c("run", "all") && !requireNamespace("quantreg", quietly = TRUE)) 
        stop("Install quantreg before running the simulations.")
    if (action == "run") {
        if (length(params) < 1L || length(params) > 2L || !grepl("^[1-9][0-9]*$", params[1L])) 
            stop("Usage: Rscript simulation.R run TASK_ID [RESULTS_DIR]")
        id <- as.integer(params[1L])
        stopifnot(id %in% tasks$task_id)
        run_task(id, if (length(params) == 2L) 
            params[2L]
        else "results/simulation")
    }
    else if (action == "summarize") {
        if (length(params) > 1L) 
            stop("Usage: Rscript simulation.R summarize [RESULTS_DIR]")
        summarize_simulation(if (length(params)) 
            params[1L]
        else "results/simulation")
    }
    else if (action == "plot") {
        if (length(params) > 2L) 
            stop("Usage: Rscript simulation.R plot [SUMMARY_CSV] [FIGURE_DIR]")
        plot_power(if (length(params)) 
            params[1L]
        else "results/simulation/summary.csv", if (length(params) == 2L) 
            params[2L]
        else "figures/power")
    }
    else if (action == "all") {
        if (length(params) > 2L) 
            stop("Usage: Rscript simulation.R all [RESULTS_DIR] [FIGURE_DIR]")
        directory <- if (length(params)) 
            params[1L]
        else "results/simulation"
        figures <- if (length(params) == 2L) 
            params[2L]
        else "figures/power"
        for (id in tasks$task_id) run_task(id, directory)
        summarize_simulation(directory)
        plot_power(file.path(directory, "summary.csv"), figures)
    }
    else stop("Choose run, summarize, plot or all.")
}

