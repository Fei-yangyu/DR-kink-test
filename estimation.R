source("simulation.R")

study_blocks <- which(blocks$tau %in% c(0.4, 0.8, 1.2, 1.6))

signature <- tools::md5sum(c("simulation.R", "functions.R", "estimation.R"))

location_task <- function(id, directory = "results/estimation") {
    out_dir <- directory
    path <- file.path(out_dir, sprintf("chunks/task%03d.rds", id))
    if (file.exists(path)) {
        cache <- readRDS(path)
        stopifnot(identical(cache$signature, signature), cache$id == id)
        return(id)
    }
    task <- tasks[id, ]
    seeds <- dataset_seeds(id)
    ans <- lapply(study_blocks, function(b) {
        block <- blocks[b, ]
        delta <- true_delta(task, block)
        t(vapply(block_indices(b), function(k) {
            z <- draw_sample(task, block, seeds[[k]])
            d <- profile_least_squares(z, threshold_grid(z$X))$delta
            c(block_id = b, delta_hat = d, wrong = sum((z$X >= d) != (z$X >= delta)))
        }, numeric(3)))
    })
    values <- do.call(rbind, ans)
    stopifnot(all(is.finite(values)), nrow(values) == length(study_blocks) * cfg$per_chunk)
    tmp <- tempfile(tmpdir = file.path(out_dir, "chunks"))
    saveRDS(list(id = id, signature = signature, values = values), tmp)
    stopifnot(file.rename(tmp, path))
    id
}

run_study <- function(workers, directory = "results/estimation") {
    out_dir <- directory
    stopifnot(workers >= 1L)
    dir.create(file.path(out_dir, "chunks"), recursive = TRUE, showWarnings = FALSE)
    cl <- parallel::makePSOCKcluster(workers)
    on.exit(parallel::stopCluster(cl))
    parallel::clusterEvalQ(cl, {
        source("estimation.R")
        TRUE
    })
    for (first in seq(1L, nrow(tasks), by = 24L)) {
        ids <- first:min(first + 23L, nrow(tasks))
        ok <- unlist(parallel::parLapplyLB(cl, ids, location_task, directory = out_dir))
        stopifnot(identical(ok, ids))
        cat(sprintf("%s  %d/%d tasks (%d datasets)\n", format(Sys.time(), "%T"), max(ids), nrow(tasks), 
            max(ids) * cfg$per_chunk * length(study_blocks)))
        flush.console()
    }
}

summarize_estimation <- function(directory = "results/estimation") {
    out_dir <- directory
    labels <- c("lower", "central", "upper")
    summarize_design <- function(i) {
        task <- tasks[i, ]
        ids <- which(tasks$scenario == task$scenario & tasks$x_dist == task$x_dist & tasks$randomized == 
            task$randomized & tasks$noise_level == task$noise_level)
        stopifnot(identical(tasks$chunk_id[ids], seq_len(cfg$chunks)))
        data <- do.call(rbind, lapply(ids, function(id) {
            z <- readRDS(file.path(out_dir, sprintf("chunks/task%03d.rds", id)))
            stopifnot(z$id == id, identical(z$signature, signature), all(is.finite(z$values)), all(z$values[, 
                "block_id"] == rep(study_blocks, each = cfg$per_chunk)))
            z$values
        }))
        ans <- lapply(study_blocks, function(b) {
            block <- blocks[b, ]
            x <- data[data[, "block_id"] == b, , drop = FALSE]
            delta <- true_delta(task, block)
            stopifnot(nrow(x) == cfg$per_chunk * cfg$chunks, all(x[, "wrong"] >= 0 & x[, "wrong"] <= 
                block$n))
            data.frame(scenario = task$scenario, noise_level = task$noise_level, randomized = task$randomized, 
                x_dist = task$x_dist, n = block$n, tau = block$tau, threshold = labels[block$slot], delta_true = delta, 
                sigma = task$sigma, beta = cfg$beta, reps = nrow(x), mean_delta = mean(x[, "delta_hat"]), 
                bias = mean(x[, "delta_hat"] - delta), sd = sd(x[, "delta_hat"]), mcr_pct = 100 * mean(x[, 
                  "wrong"])/block$n, assignment = task$assignment, baseline = task$baseline, master_seed = cfg$seed, 
                block_id = b, first_task_id = i)
        })
        do.call(rbind, ans)
    }
    d <- do.call(rbind, lapply(which(tasks$chunk_id == 1L), summarize_design))
    key <- c("x_dist", "assignment", "baseline", "sigma", "n", "tau", "threshold")
    stopifnot(nrow(d) == 576L, all(d$reps == 1000L), sum(d$reps) == 576000L, !anyDuplicated(d[key]), 
        !anyNA(d), all(d$sd >= 0), max(abs(d$mean_delta - d$delta_true - d$bias)) < 1e-12)
    write.csv(d, file.path(out_dir, "summary.csv"), row.names = FALSE)
    for (j in seq_along(labels)) {
        tab <- d[d$x_dist == "normal" & d$threshold == labels[j] & d$tau %in% c(0.8, 1.6), ]
        out <- expand.grid(baseline = unname(base_labels), assignment = c("PI", "PII"), sigma = c(0.5, 
            1), stringsAsFactors = FALSE, KEEP.OUT.ATTRS = FALSE)
        out <- out[c("sigma", "assignment", "baseline")]
        for (nn in cfg$n) for (tt in c(0.8, 1.6)) {
            cells <- tab[tab$n == nn & tab$tau == tt, ]
            cells <- cells[order(cells$sigma, cells$assignment, cells$baseline), ]
            stopifnot(nrow(cells) == 12L, all(cells$baseline == out$baseline), all(cells$assignment == 
                out$assignment), all(cells$sigma == out$sigma))
            prefix <- sprintf("n%d_tau%.1f_", nn, tt)
            out[[paste0(prefix, "Bias")]] <- sub("^-0.000$", "0.000", sprintf("%.3f", cells$bias))
            out[[paste0(prefix, "SD")]] <- sprintf("%.3f", cells$sd)
            out[[paste0(prefix, "MCR_pct")]] <- sprintf("%.2f", cells$mcr_pct)
        }
        write.csv(out, file.path(out_dir, sprintf("Table_S%d_%s.csv", j, labels[j])), row.names = FALSE)
    }
    cat("PASS: 576 estimation settings, 576,000 datasets. Written summary.csv and Tables S1-S3.\n")
}

if (sys.nframe() == 0L) {
    args <- commandArgs(trailingOnly = TRUE)
    action <- if (length(args) && args[1L] %in% c("run", "summarize")) 
        args[1L]
    else "run"
    if (length(args) && args[1L] %in% c("run", "summarize")) 
        args <- args[-1L]
    if (action == "summarize") {
        if (length(args) > 1L) 
            stop("Usage: Rscript estimation.R summarize [RESULTS_DIR]")
        summarize_estimation(if (length(args)) 
            args[1L]
        else "results/estimation")
    }
    else {
        if (length(args) > 2L) 
            stop("Usage: Rscript estimation.R [run] [WORKERS] [RESULTS_DIR]")
        workers <- if (length(args)) 
            as.integer(args[1L])
        else 1L
        directory <- if (length(args) == 2L) 
            args[2L]
        else "results/estimation"
        stopifnot(is.finite(workers), workers >= 1L)
        run_study(workers, directory)
        summarize_estimation(directory)
    }
}

