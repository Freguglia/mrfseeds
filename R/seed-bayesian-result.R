#' Bayesian Inference Results Class
#'
#' An R6 class that stores and summarizes results from Bayesian inference
#' via Metropolis-Hastings seed models.
#'
#' @details
#' The `seedBayesianResult` class encapsulates:
#' - The MCMC chain with all sampled parameters
#' - Seed information and corresponding image
#' - Acceptance rates for parameters and positions
#' - Methods for posterior inference and visualization
#'
#' @examples
#' \dontrun{
#' # Run Bayesian inference
#' bayes <- seedBayesian$new(image = img, seeds_info = seeds_info,
#'                           ncolors = 2, priors = priors)
#' result <- bayes$run(n_iter = 5000)
#'
#' # Print posterior summary
#' print(result)
#'
#' # Plot trace plots
#' result$plot_traces()
#' }
#'
#' @export
seedBayesianResult <- R6Class(
  "seedBayesianResult",
  public = list(

    #' @description
    #' Initialize a Bayesian inference result object
    #'
    #' @param chain A matrix with MCMC samples. Rows are iterations, columns are parameters
    #' @param seeds A list of seed specifications with positions and colors
    #' @param image An `imageData` object used in the inference
    #' @param ncolors Integer. Number of color categories
    #' @param image_continuous An `imageData` object for continuous image data
    #'
    #' @return A seedBayesianResult object
    initialize = function(chain, seeds, image, ncolors = NULL, image_continuous = NULL) {
      private$.chain            <- chain
      private$.seeds            <- seeds
      private$.image            <- image
      private$.image_continuous <- image_continuous
      nseeds <- length(seeds)
      mh_names    <- c("alpha", "beta", paste0("delta", seq_len(nseeds)))
      noise_names <- if (!is.null(ncolors)) c(paste0("mu", seq_len(ncolors)), "sigma2") else character(0)
      private$.mh_param_names <- mh_names
      private$.param_names    <- c(mh_names, noise_names)
      private$.pos_names   <- c(rbind(paste0("x_", seq_len(nseeds)),
                                      paste0("y_", seq_len(nseeds))))
      if (nrow(chain) > 1L) {
        par_diff <- diff(chain[, private$.mh_param_names, drop = FALSE])
        pos_diff <- diff(chain[, private$.pos_names,      drop = FALSE])
        private$.accept_rate_param <- mean(rowSums(par_diff != 0) > 0)
        private$.accept_rate_pos   <- mean(rowSums(pos_diff != 0) > 0)
      } else {
        private$.accept_rate_param <- NA_real_
        private$.accept_rate_pos   <- NA_real_
      }
    },

    #' @description
    #' Print a summary of posterior inference results
    #'
    #' @param burn_in Integer. Number of burn-in iterations to discard.
    #'   If NULL, uses 20% of the chain length
    #' @param ... Additional arguments (unused)
    #'
    #' @return Invisibly returns `self`
    print = function(burn_in = NULL, ...) {
      n <- nrow(private$.chain)
      if (is.null(burn_in)) burn_in <- floor(0.2 * n)
      cat("<seedBayesianResult>\n")
      cat(sprintf("  chain               : %d iterations  (summarising from %d)\n", n, burn_in + 1L))
      cat(sprintf("  acceptance (params) : %.1f%%\n", 100 * private$.accept_rate_param))
      cat(sprintf("  acceptance (pos)    : %.1f%%\n", 100 * private$.accept_rate_pos))
      cat("  posterior (mean  [95% CI]):\n")
      ci    <- self$credible_interval(level = 0.95, burn_in = burn_in)
      means <- self$posterior_mean(burn_in = burn_in)
      for (nm in private$.param_names) {
        row <- ci[ci$param == nm, ]
        cat(sprintf("    %-10s  %.4f  [%.4f, %.4f]\n",
                    nm, means[[nm]], row$lower, row$upper))
      }
      invisible(self)
    },

    #' @description
    #' Compute posterior mean of all parameters
    #'
    #' @param burn_in Integer. Number of burn-in iterations to discard
    #'
    #' @return A numeric vector with posterior means
    posterior_mean = function(burn_in = NULL) {
      colMeans(private$get_param_chain(burn_in))
    },

    #' @description
    #' Compute credible intervals for all parameters
    #'
    #' @param level Numeric. Credible interval level (default 0.95 for 95% CI)
    #' @param burn_in Integer. Number of burn-in iterations to discard
    #'
    #' @return A data.frame with columns: param, lower, upper
    credible_interval = function(level = 0.95, burn_in = NULL) {
      a      <- (1 - level) / 2
      bounds <- apply(private$get_param_chain(burn_in), 2, quantile, probs = c(a, 1 - a))
      data.frame(
        param = private$.param_names,
        lower = bounds[1, ],
        upper = bounds[2, ],
        row.names = NULL
      )
    },

    #' @description
    #' Plot MCMC trace plots for all parameters
    #'
    #' @param burn_in Integer. Number of burn-in iterations to discard
    #'
    #' @importFrom ggplot2 ggplot geom_line facet_wrap labs theme_bw theme aes
    #' @return A ggplot2 object with faceted trace plots
    plot_traces = function(burn_in = NULL) {
      n <- nrow(private$.chain)
      if (is.null(burn_in)) burn_in <- floor(0.2 * n)
      long_df <- private$chain_long(burn_in)
      ggplot(long_df, aes(x = iteration, y = value)) +
        geom_line(linewidth = 0.3, alpha = 0.8) +
        facet_wrap(~param, scales = "free_y", ncol = 1) +
        labs(x = "Iteration", y = NULL, title = "MCMC Traces") +
        theme_bw(base_size = 11) +
        theme(strip.text = element_text(face = "bold"))
    },

    #' @description
    #' Plot posterior density distributions
    #'
    #' @param burn_in Integer. Number of burn-in iterations to discard
    #'
    #' @return A ggplot2 object with density plots and posterior means marked
    plot_densities = function(burn_in = NULL) {
      n <- nrow(private$.chain)
      if (is.null(burn_in)) burn_in <- floor(0.2 * n)
      long_df <- private$chain_long(burn_in)
      mean_df <- data.frame(
        param    = private$.param_names,
        mean_val = as.numeric(self$posterior_mean(burn_in))
      )
      mean_df$param <- factor(mean_df$param, levels = private$.param_names)
      ggplot(long_df, aes(x = value)) +
        geom_density(fill = "steelblue", alpha = 0.4) +
        geom_vline(data = mean_df, aes(xintercept = mean_val),
                   linetype = "dashed", color = "firebrick") +
        facet_wrap(~param, scales = "free", ncol = 2) +
        labs(x = NULL, y = "Density", title = "Posterior Distributions") +
        theme_bw(base_size = 11) +
        theme(strip.text = element_text(face = "bold"))
    },

    #' @description
    #' Plot posterior distributions of influence radii
    #'
    #' @details
    #' Plots the posterior distribution of `delta/beta - 1` for each seed,
    #' representing the influence radius
    #'
    #' @param burn_in Integer. Number of burn-in iterations to discard
    #'
    #' @importFrom ggplot2 geom_density geom_vline
    #' @return A ggplot2 object showing influence radius densities
    plot_radii = function(burn_in = NULL) {
      chain  <- private$get_param_chain(burn_in)
      nseeds <- length(private$.seeds)
      radii_list <- lapply(seq_len(nseeds), function(s) {
        r <- chain[, paste0("delta", s)] / chain[, "beta"] - 1
        data.frame(seed = paste0("seed ", s), radius = r)
      })
      radii_df       <- do.call(rbind, radii_list)
      radii_df$seed  <- factor(radii_df$seed)
      valid_df       <- radii_df[radii_df$radius > 0, ]

      if (nrow(valid_df) == 0) {
        return(ggplot() +
                 annotate("text", x = 0.5, y = 0.5,
                          label = "No positive radii in posterior samples") +
                 theme_void())
      }

      frac_valid <- tapply(radii_df$radius > 0, radii_df$seed, mean)
      caption <- paste(
        sapply(names(frac_valid), function(s)
          sprintf("%s: %.0f%% positive", s, 100 * frac_valid[[s]])),
        collapse = "  |  "
      )

      ggplot(valid_df, aes(x = radius)) +
        geom_density(fill = "darkorange", alpha = 0.4) +
        geom_vline(xintercept = 0, linetype = "dotted") +
        facet_wrap(~seed, scales = "free") +
        labs(x = "\u03b4/\u03b2 - 1", y = "Density",
             title = "Posterior: influence radius per seed",
             caption = caption) +
        theme_bw(base_size = 11) +
        theme(strip.text = element_text(face = "bold"))
    },

    #' @description
    #' Plot image with posterior seed influence circles
    #'
    #' @param n_samples Integer. Number of posterior samples to display
    #' @param burn_in Integer. Number of burn-in iterations to discard
    #'
    #' @importFrom ggplot2 coord_fixed geom_path geom_point
    #' @return A ggplot2 object showing image with overlaid influence circles
    plot_image = function(n_samples = 200, burn_in = NULL) {
      chain  <- private$get_chain(burn_in)
      n_kept <- nrow(chain)
      idx    <- sample(seq_len(n_kept), min(n_samples, n_kept))
      sub    <- chain[idx, , drop = FALSE]
      nseeds <- length(private$.seeds)
      nrows  <- private$.image$dim[1]
      ncols  <- private$.image$dim[2]
      theta  <- seq(0, 2 * pi, length.out = 100)

      circle_rows <- list()
      for (i in seq_along(idx)) {
        beta_i <- sub[i, "beta"]
        for (s in seq_len(nseeds)) {
          r <- sub[i, paste0("delta", s)] / beta_i - 1
          if (!is.na(r) && r > 0) {
            px <- sub[i, paste0("x_", s)]
            py <- sub[i, paste0("y_", s)]
            circle_rows <- c(circle_rows, list(data.frame(
              x     = px + r * cos(theta),
              y     = py + r * sin(theta),
              group = paste(i, s, sep = "_")
            )))
          }
        }
      }

      p <- private$.image$plot() +
        coord_fixed(xlim   = c(0.5, nrows + 0.5),
                    ylim   = c(0.5, ncols + 0.5),
                    expand = FALSE)

      if (length(circle_rows) > 0) {
        circle_df <- do.call(rbind, circle_rows)
        p <- p + geom_path(
          data        = circle_df,
          aes(x = x, y = y, group = group),
          color       = "red",
          alpha       = 0.12,
          linewidth   = 0.3,
          inherit.aes = FALSE
        )
      }

      center_list <- lapply(seq_len(nseeds), function(s) {
        data.frame(
          x = mean(sub[, paste0("x_", s)]),
          y = mean(sub[, paste0("y_", s)])
        )
      })
      center_df <- do.call(rbind, center_list)
      p + geom_point(
        data        = center_df,
        aes(x = x, y = y),
        shape = 3, size = 3, color = "white", stroke = 1,
        inherit.aes = FALSE
      )
    },

    #' @description
    #' Plot posterior seed positions with density heatmap
    #'
    #' @param burn_in Integer. Number of burn-in iterations to discard
    #'
    #' @importFrom ggplot2 element_text geom_bin2d scale_alpha_continuous annotate after_stat
    #' @return A ggplot2 object showing posterior seed position density
    plot_positions = function(burn_in = NULL) {
      chain  <- private$get_chain(burn_in)
      nseeds <- length(private$.seeds)
      nrows  <- private$.image$dim[1]
      ncols  <- private$.image$dim[2]

      pos_list <- lapply(seq_len(nseeds), function(s) {
        data.frame(
          x    = chain[, paste0("x_", s)],
          y    = chain[, paste0("y_", s)],
          seed = paste0("seed ", s)
        )
      })
      pos_df      <- do.call(rbind, pos_list)
      pos_df$seed <- factor(pos_df$seed)

      init_df <- data.frame(
        x    = sapply(private$.seeds, function(s) s$position[1]),
        y    = sapply(private$.seeds, function(s) s$position[2]),
        seed = factor(paste0("seed ", seq_len(nseeds)))
      )

      # imagem contínua embaixo (quando disponível) + heatmap via alpha, pois "fill" já mapeia o valor do pixel
      if (!is.null(private$.image_continuous)) {
        p <- private$.image_continuous$plot() +
          geom_bin2d(data = pos_df, aes(x = x, y = y, alpha = after_stat(count), fill = NULL),
                     binwidth = 1, fill = "red", inherit.aes = FALSE) +
          scale_alpha_continuous(range = c(0.15, 0.9), name = "Count") +
          coord_fixed(xlim   = c(0.5, nrows + 0.5),
                      ylim   = c(0.5, ncols + 0.5),
                      expand = FALSE)
      } else {
        p <- ggplot(pos_df, aes(x = x, y = y)) +
          geom_bin2d(binwidth = 1) +
          annotate("rect",
                   xmin = 0.5, xmax = nrows + 0.5,
                   ymin = 0.5, ymax = ncols + 0.5,
                   fill = NA, color = "grey50", linetype = "dashed") +
          ggplot2::scale_fill_viridis_c(option = "magma") +
          coord_fixed()
      }

      p +
        geom_point(data = init_df, aes(x = x, y = y),
                   shape = 3, size = 3, color = "firebrick", stroke = 1,
                   inherit.aes = FALSE) +
        #facet_wrap(~seed) +
        labs(x = "x", y = "y",
             title = "Posterior: seed positions") +
        theme_bw(base_size = 11) +
        theme(strip.text = element_text(face = "bold"))
    },

    #' @description
    #' Plot trace of log pseudo-likelihood across iterations
    #'
    #' @param burn_in Integer. Number of burn-in iterations to discard
    #'
    #' @return A ggplot2 object with log pseudo-likelihood trace
    plot_logpl_trace = function(burn_in = NULL) {
      n <- nrow(private$.chain)
      if (is.null(burn_in)) burn_in <- floor(0.2 * n)
      ch <- private$get_chain(burn_in)
      df <- data.frame(
        iteration = seq(burn_in + 1L, burn_in + nrow(ch)),
        log_pl    = ch[, "log_pl"]
      )
      ggplot(df, aes(x = iteration, y = log_pl)) +
        geom_line(linewidth = 0.3, alpha = 0.8, color = "steelblue") +
        labs(x = "Iteração", y = "log pseudo-verossimilhança",
             title = "Trace: log pseudo-verossimilhança") +
        theme_bw(base_size = 11)
    }
  ),
  active = list(

    #' @field chain The matrix of all MCMC iterations
    chain             = function() private$.chain,

    #' @field image The `imageData` object
    image             = function() private$.image,

    #' @field image_continuous The continuous `imageData` object or NULL
    image_continuous  = function() private$.image_continuous,

    #' @field seeds A list of seed specifications
    seeds             = function() private$.seeds,

    #' @field accept_rate_param Proportion of accepted parameter proposals
    accept_rate_param = function() private$.accept_rate_param,

    #' @field accept_rate_pos Proportion of accepted position proposals
    accept_rate_pos   = function() private$.accept_rate_pos
  ),
  private = list(
    get_chain = function(burn_in) {
      n <- nrow(private$.chain)
      if (is.null(burn_in)) burn_in <- floor(0.2 * n)
      if (burn_in >= n) stop("burn_in must be less than the chain length")
      private$.chain[seq(burn_in + 1L, n), , drop = FALSE]
    },
    get_param_chain = function(burn_in) {
      private$get_chain(burn_in)[, private$.param_names, drop = FALSE]
    },
    chain_long = function(burn_in) {
      nm     <- private$.param_names
      ch     <- private$get_param_chain(burn_in)
      n_kept <- nrow(ch)
      df <- do.call(rbind, lapply(nm, function(p) {
        data.frame(
          iteration = seq(burn_in + 1L, burn_in + n_kept),
          param     = p,
          value     = ch[, p]
        )
      }))
      df$param <- factor(df$param, levels = nm)
      df
    },
    .chain             = NULL,
    .seeds             = NULL,
    .image             = NULL,
    .image_continuous  = NULL,
    .accept_rate_param = NULL,
    .accept_rate_pos   = NULL,
    .param_names       = NULL,
    .mh_param_names    = NULL,
    .pos_names         = NULL
  )
)
