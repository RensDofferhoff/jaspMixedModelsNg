# Native theme-free Vega-Lite v6 plots for `jaspMixedModelsNg` via `jaspGraphsNg`.

.mm_canon_term_lookup <- function(comps, orig_to_safe, available_keys) {
  sv <- unname(orig_to_safe[comps[comps %in% names(orig_to_safe)]])
  if (length(sv) == 0L) return(NULL)
  cand <- paste(sv, collapse = ":")
  if (cand %in% available_keys) return(cand)
  key_canon <- paste(sort(sv), collapse = ":")
  avail_canon <- vapply(available_keys, function(k) {
    paste(sort(strsplit(k, ":", fixed = TRUE)[[1L]]), collapse = ":")
  }, character(1L))
  idx <- match(key_canon, avail_canon)
  if (!is.na(idx)) available_keys[idx] else NULL
}

.mm_combine_factor_cols <- function(df, cols) {
  if (length(cols) == 1L) {
    v <- df[[cols[1L]]]
    return(list(vals = as.character(v), levels = jaspNg::jasp_factor_levels(v, observed_only = TRUE)))
  }
  comb <- do.call(paste, c(lapply(cols, function(c) as.character(df[[c]])), list(sep = " / ")))
  lvl_list <- lapply(cols, function(c) jaspNg::jasp_factor_levels(df[[c]], observed_only = TRUE))
  grid <- do.call(expand.grid, c(rev(lvl_list), list(stringsAsFactors = FALSE)))
  grid <- grid[, rev(seq_len(ncol(grid))), drop = FALSE]
  lvls <- do.call(paste, c(as.list(grid), list(sep = " / ")))
  list(vals = comb, levels = lvls[lvls %in% unique(comb)])
}

.mm_compute_cell_summary <- function(bg_df, x_lvls, t_lvls, ci_type, ci_level,
                                     model_emm_df = NULL, x_cols = character(0),
                                     t_cols = character(0), p_cols = character(0),
                                     panel_vals = character(0)) {
  ci_lvl <- as.numeric(ci_level)[1L]
  has_trace <- length(t_lvls) > 0L

  # Optionally compute Cousineau-Morey within-subject correction across cells per bg unit
  if (identical(ci_type, "within") && nrow(bg_df) > 0L) {
    n_cells <- length(unique(paste(bg_df$x_lbl, bg_df$t_lbl, sep = "\x1f")))
    subj_means <- tapply(bg_df$y_val, bg_df$bg_id, jaspStatsNg::js_safe_mean)
    grand_mean <- jaspStatsNg::js_safe_mean(bg_df$y_val)
    bg_df$y_adj <- bg_df$y_val - unname(subj_means[bg_df$bg_id]) + grand_mean
    morey_mult <- if (n_cells > 1L) sqrt(n_cells / (n_cells - 1.0)) else 1.0
  } else {
    bg_df$y_adj <- bg_df$y_val
    morey_mult <- 1.0
  }

  rows <- list()
  ts <- if (has_trace) t_lvls else "__single__"
  # Vary x fastest inside each trace (matching Classic afex_plot & Python NG EstimatesTable order)
  for (tv in ts) {
    for (xv in x_lvls) {
      mask <- (bg_df$x_lbl == xv)
      if (has_trace) mask <- mask & (bg_df$t_lbl == tv)
      sub <- bg_df[mask, , drop = FALSE]
      n <- nrow(sub)

      est <- NA_real_; lo <- NA_real_; hi <- NA_real_
      # Classic `afex::afex_plot` ALWAYS uses model EMMs (response scale for GLMM)
      # as foreground point estimates across ALL `plotCiType` modes ("model", "mean",
      # "within", "between", "none"); `plotCiType` only selects the error-bar source.
      hit <- NULL
      if (!is.null(model_emm_df) && nrow(model_emm_df) > 0L) {
        m_mask <- rep(TRUE, nrow(model_emm_df))
        if (length(p_cols) > 0L) {
          m_mask <- m_mask & (.mm_combine_factor_cols(model_emm_df, p_cols)$vals == panel_vals)
        }
        m_mask <- m_mask & (.mm_combine_factor_cols(model_emm_df, x_cols)$vals == xv)
        if (has_trace) {
          m_mask <- m_mask & (.mm_combine_factor_cols(model_emm_df, t_cols)$vals == tv)
        }
        cand <- model_emm_df[m_mask, , drop = FALSE]
        if (nrow(cand) > 0L) {
          hit <- cand
          est <- jaspStatsNg::js_safe_mean(hit$estimate)
        }
      }

      if (!is.finite(est) && n > 0L) {
        est <- jaspStatsNg::js_safe_mean(sub$y_val)
      }

      if (is.finite(est)) {
        if (identical(ci_type, "model") && !is.null(hit)) {
          lo <- jaspStatsNg::js_safe_mean(hit$lower)
          hi <- jaspStatsNg::js_safe_mean(hit$upper)
        } else if (!identical(ci_type, "none") && n > 1L) {
          vals_for_se <- if (identical(ci_type, "within")) sub$y_adj else sub$y_val
          se <- (jaspStatsNg::js_safe_std(vals_for_se) * morey_mult) / sqrt(n)
          ci <- jaspStatsNg::js_t_ci(est, se, df = n - 1L, ci_level = ci_lvl)
          lo <- ci[1L]
          hi <- ci[2L]
        }
      }

      if (is.finite(est)) {
        rows[[length(rows) + 1L]] <- data.frame(
          x_lbl = xv,
          t_lbl = if (has_trace) tv else "__single__",
          mean  = est,
          lo    = if (is.finite(lo)) lo else est,
          hi    = if (is.finite(hi)) hi else est,
          stringsAsFactors = FALSE
        )
      }
    }
  }
  if (length(rows) == 0L) return(data.frame())
  do.call(rbind, rows)
}

.mm_single_effects_vl_spec <- function(bg_slice, summary_df, x_lvls, t_lvls,
                                       x_title, y_title, trace_title, opts) {
  has_trace  <- length(t_lvls) > 0L
  n_x        <- length(x_lvls)
  n_t        <- if (has_trace) length(t_lvls) else 1L
  dodge_w    <- if (has_trace) as.numeric(opts$plot_dodge) else 0.0
  alpha_val  <- max(0.05, min(1.0, as.numeric(opts$plot_transparency)))
  rel_data   <- max(0.2, as.numeric(opts$plot_relative_size_data))
  show_ci    <- !identical(opts$plot_ci_type, "none")
  elem       <- as.character(opts$plot_background_element)

  use_color  <- has_trace && (isTRUE(opts$plot_levels_by_color) || isTRUE(opts$plot_levels_by_fill))
  use_shape  <- has_trace && isTRUE(opts$plot_levels_by_shape)
  use_dash   <- has_trace && isTRUE(opts$plot_levels_by_linetype)

  show_leg   <- has_trace && !identical(opts$plot_legend_position, "none")
  leg_orient <- if (show_leg) opts$plot_legend_position else NULL
  make_leg   <- function() if (show_leg) jaspGraphsNg::vl_legend(title = trace_title, orient = leg_orient) else NULL

  col_enc   <- if (use_color) jaspGraphsNg::vl_n("t_lbl", title = trace_title, sort = t_lvls, legend = make_leg()) else NULL
  shape_enc <- if (use_shape) jaspGraphsNg::vl_n("t_lbl", title = trace_title, sort = t_lvls, legend = make_leg()) else NULL
  dash_enc  <- if (use_dash)  jaspGraphsNg::vl_n("t_lbl", title = trace_title, sort = t_lvls, legend = make_leg()) else NULL

  calc_x_pos <- function(xv, tv) {
    xi <- match(xv, x_lvls) - 1.0
    if (!has_trace || n_t <= 1L) return(xi)
    xi + (((match(tv, t_lvls) - 1.0) / (n_t - 1.0)) - 0.5) * dodge_w
  }

  x_axis  <- jaspGraphsNg::vl_axis(
    values    = seq.int(0L, n_x - 1L),
    labelExpr = jaspGraphsNg::jg_build_label_expr(x_lvls),
    grid      = FALSE,
    title     = x_title
  )
  x_scale <- jaspGraphsNg::vl_scale(domain = c(-0.5, n_x - 0.5))
  y_scale <- jaspGraphsNg::vl_scale(zero = FALSE)

  layers <- list()
  axis_done <- FALSE
  enc_x <- function(field) {
    if (!axis_done) {
      axis_done <<- TRUE
      jaspGraphsNg::vl_q(field, axis = x_axis, scale = x_scale)
    } else {
      jaspGraphsNg::vl_q(field, scale = x_scale)
    }
  }
  enc_y <- function(field) jaspGraphsNg::vl_q(field, title = y_title, scale = y_scale)
  add_layer <- function(chart, enc, selectable = FALSE) {
    lyr <- do.call(jaspGraphsNg::vl_encode, c(list(chart), enc))
    if (isTRUE(selectable)) {
      lyr <- lyr |> jaspGraphsNg::vl_params(jaspGraphsNg::vl_select_points("jasp_select", fields = "_row_id", toggle = TRUE))
    }
    layers[[length(layers) + 1L]] <<- lyr
  }

  # 1. Background element layer(s)
  if (nrow(bg_slice) > 0L) {
    bg_slice$x_base <- calc_x_pos(bg_slice$x_lbl, bg_slice$t_lbl)
    cell_span <- if (has_trace && n_t > 1L) max(0.08, dodge_w / (n_t * 1.4)) else 0.18

    if (elem %in% c("violin", "boxplot", "boxjitter")) {
      box_parts <- list()
      vio_parts <- list()
      out_parts <- list()
      elem_w <- min(1.2, max(0.3, as.numeric(opts$plot_element_width)))
      ts <- if (has_trace) t_lvls else "__single__"

      for (xv in x_lvls) {
        for (tv in ts) {
          m <- bg_slice$x_lbl == xv
          if (has_trace) m <- m & (bg_slice$t_lbl == tv)
          sub <- bg_slice[m, , drop = FALSE]
          if (nrow(sub) == 0L) next
          xp <- sub$x_base[1L]
          gv <- sub$y_val
          gr <- sub$`_row_id`

          if (identical(elem, "violin") && length(gv) >= 2L && (max(gv) - min(gv)) > 0) {
            d <- jaspGraphsNg::jg_fft_kde(gv, n_grid = 64L)
            pk <- max(d$y); if (!is.finite(pk) || pk <= 0) pk <- 1.0
            sc <- (d$y / pk) * cell_span * elem_w
            vio_parts[[length(vio_parts) + 1L]] <- data.frame(
              x_lbl = xv, t_lbl = tv, value = as.numeric(d$x),
              x_lo = xp - sc, x_hi = xp + sc,
              cell_id = paste(xv, tv, sep = "|"),
              stringsAsFactors = FALSE
            )
          }

          if (elem %in% c("boxplot", "boxjitter")) {
            qs <- unname(stats::quantile(gv, probs = c(0.25, 0.50, 0.75), names = FALSE))
            iqr <- qs[3L] - qs[1L]
            is_out <- (gv < qs[1L] - 1.5 * iqr) | (gv > qs[3L] + 1.5 * iqr)
            inl <- gv[!is_out]
            hw <- cell_span * 0.75 * elem_w
            box_parts[[length(box_parts) + 1L]] <- data.frame(
              x_lbl = xv, t_lbl = tv, x = xp, x_lo = xp - hw, x_hi = xp + hw,
              w_lo = if (length(inl) > 0L) min(inl) else min(gv),
              q1 = qs[1L], median = qs[2L], q3 = qs[3L],
              w_hi = if (length(inl) > 0L) max(inl) else max(gv),
              stringsAsFactors = FALSE
            )
            if (identical(elem, "boxplot") && any(is_out)) {
              out_parts[[length(out_parts) + 1L]] <- data.frame(
                `_row_id` = as.integer(gr[is_out]),
                x_lbl = xv, t_lbl = tv, x = xp, value = as.numeric(gv[is_out]),
                check.names = FALSE, stringsAsFactors = FALSE
              )
            }
          }
        }
      }

      if (length(vio_parts) > 0L) {
        vdf <- do.call(rbind, vio_parts)
        v_enc <- list(
          x = enc_x("x_lo"), x2 = jaspGraphsNg::vl_field("x_hi"),
          y = enc_y("value"), detail = jaspGraphsNg::vl_n("cell_id")
        )
        if (!is.null(col_enc)) v_enc$color <- col_enc
        add_layer(
          jaspGraphsNg::vl_chart(vdf) |>
            jaspGraphsNg::vl_mark_area(orient = "horizontal", opacity = alpha_val * 0.55, strokeWidth = 1.0, clip = TRUE),
          v_enc
        )
      }
      if (length(box_parts) > 0L) {
        bdf <- do.call(rbind, box_parts)
        w_enc <- list(x = enc_x("x"), y = enc_y("w_lo"), y2 = jaspGraphsNg::vl_field("w_hi"))
        if (!is.null(col_enc)) w_enc$color <- col_enc
        add_layer(jaspGraphsNg::vl_chart(bdf) |> jaspGraphsNg::vl_mark_rule(strokeWidth = 1.2, opacity = alpha_val, clip = TRUE), w_enc)

        r_enc <- list(
          x = jaspGraphsNg::vl_q("x_lo", scale = x_scale), x2 = jaspGraphsNg::vl_field("x_hi"),
          y = enc_y("q1"), y2 = jaspGraphsNg::vl_field("q3"),
          tooltip = list(
            jaspGraphsNg::vl_tooltip("x_lbl:N", title = x_title),
            jaspGraphsNg::vl_tooltip("q1:Q", format = ".3f", title = "Q1"),
            jaspGraphsNg::vl_tooltip("median:Q", format = ".3f", title = "Median"),
            jaspGraphsNg::vl_tooltip("q3:Q", format = ".3f", title = "Q3")
          )
        )
        if (!is.null(col_enc)) r_enc$color <- col_enc
        add_layer(jaspGraphsNg::vl_chart(bdf) |> jaspGraphsNg::vl_mark_rect(opacity = alpha_val * 0.7, strokeWidth = 1.0, clip = TRUE), r_enc)

        add_layer(
          jaspGraphsNg::vl_chart(bdf) |> jaspGraphsNg::vl_mark_rule(strokeWidth = 2.0, clip = TRUE),
          list(x = jaspGraphsNg::vl_q("x_lo", scale = x_scale), x2 = jaspGraphsNg::vl_field("x_hi"), y = enc_y("median"))
        )
      }
      if (length(out_parts) > 0L) {
        odf <- do.call(rbind, out_parts)
        o_enc <- list(
          x = enc_x("x"), y = enc_y("value"),
          opacity = jaspGraphsNg::vl_cond("jasp_select", 0.9, 0.35),
          size    = jaspGraphsNg::vl_cond("jasp_select", 55, 32),
          tooltip = list(
            jaspGraphsNg::vl_tooltip("_row_id:Q", title = "Row"),
            jaspGraphsNg::vl_tooltip("x_lbl:N", title = x_title),
            jaspGraphsNg::vl_tooltip("value:Q", format = ".3f", title = y_title)
          )
        )
        if (!is.null(col_enc)) o_enc$color <- col_enc
        add_layer(jaspGraphsNg::vl_chart(odf) |> jaspGraphsNg::vl_mark_circle(clip = TRUE), o_enc, selectable = TRUE)
      }
    }

    if (elem %in% c("jitter", "beeswarm", "boxjitter")) {
      jw <- min(cell_span * 0.8, max(0.0, as.numeric(opts$plot_jitter_width)))
      jh <- max(0.0, as.numeric(opts$plot_jitter_height))
      seed_val <- if (isTRUE(opts$set_seed)) as.integer(opts$seed) else 42L
      jdf <- bg_slice
      if (identical(elem, "beeswarm")) {
        cell_key <- if (has_trace) paste(jdf$x_lbl, jdf$t_lbl, sep = "|") else as.character(jdf$x_lbl)
        x_off <- numeric(nrow(jdf))
        u_cells <- unique(cell_key)
        for (ci in seq_along(u_cells)) {
          idx <- which(cell_key == u_cells[[ci]])
          x_off[idx] <- jaspGraphsNg::jg_beeswarm_offsets(jdf$y_val[idx], max_jitter = jw, seed = seed_val + ci - 1L)
        }
        jdf$x_jit <- jdf$x_base + x_off
        jdf$y_jit <- jdf$y_val + if (jh > 0) jaspNg::jasp_with_seed(seed_val, stats::runif(nrow(jdf), -jh, jh)) else 0.0
      } else {
        jaspNg::jasp_with_seed(seed_val, {
          jdf$x_jit <- jdf$x_base + if (jw > 0) stats::runif(nrow(jdf), -jw, jw) else 0.0
          jdf$y_jit <- jdf$y_val  + if (jh > 0) stats::runif(nrow(jdf), -jh, jh) else 0.0
        })
      }
      pt_tt <- list(
        jaspGraphsNg::vl_tooltip("_row_id:Q", title = "Row"),
        jaspGraphsNg::vl_tooltip("x_lbl:N", title = x_title),
        jaspGraphsNg::vl_tooltip("y_val:Q", format = ".3f", title = y_title)
      )
      if (has_trace) {
        pt_tt <- c(list(pt_tt[[1L]], jaspGraphsNg::vl_tooltip("t_lbl:N", title = trace_title)), pt_tt[2:3])
      }
      j_enc <- list(
        x = enc_x("x_jit"), y = enc_y("y_jit"),
        opacity = jaspGraphsNg::vl_cond("jasp_select", min(1.0, alpha_val + 0.15), max(0.15, alpha_val * 0.35)),
        size    = jaspGraphsNg::vl_cond("jasp_select", 56, 30),
        tooltip = pt_tt
      )
      if (!is.null(col_enc))   j_enc$color <- col_enc
      if (!is.null(shape_enc)) j_enc$shape <- shape_enc
      add_layer(jaspGraphsNg::vl_chart(jdf) |> jaspGraphsNg::vl_mark_point(filled = TRUE, strokeWidth = 0.4, clip = TRUE),
                j_enc, selectable = TRUE)
    }

    if (identical(elem, "count")) {
      cdf <- bg_slice
      cdf$key <- paste(cdf$x_lbl, cdf$t_lbl, round(cdf$y_val, 4), sep = "|")
      tab <- table(cdf$key)
      uniq_df <- cdf[!duplicated(cdf$key), , drop = FALSE]
      uniq_df$cnt <- as.integer(tab[uniq_df$key])
      c_enc <- list(
        x = enc_x("x_base"), y = enc_y("y_val"),
        size = jaspGraphsNg::vl_q("cnt", title = "Count", legend = NULL),
        tooltip = list(
          jaspGraphsNg::vl_tooltip("x_lbl:N", title = x_title),
          jaspGraphsNg::vl_tooltip("y_val:Q", format = ".3f", title = y_title),
          jaspGraphsNg::vl_tooltip("cnt:Q", title = "Count")
        )
      )
      if (!is.null(col_enc))   c_enc$color <- col_enc
      if (!is.null(shape_enc)) c_enc$shape <- shape_enc
      add_layer(jaspGraphsNg::vl_chart(uniq_df) |> jaspGraphsNg::vl_mark_point(filled = TRUE, opacity = alpha_val, clip = TRUE), c_enc)
    }
  }

  # 2. Foreground means, error bars, and connecting lines
  if (nrow(summary_df) > 0L) {
    summary_df$x_pos <- calc_x_pos(summary_df$x_lbl, summary_df$t_lbl)

    if (show_ci) {
      eb_enc <- list(x = enc_x("x_pos"), y = enc_y("lo"), y2 = jaspGraphsNg::vl_field("hi"))
      if (!is.null(col_enc)) eb_enc$color <- col_enc
      add_layer(jaspGraphsNg::vl_chart(summary_df) |> jaspGraphsNg::vl_mark_rule(strokeWidth = 1.6 * rel_data, clip = TRUE), eb_enc)

      for (bnd in c("lo", "hi")) {
        tk_enc <- list(x = jaspGraphsNg::vl_q("x_pos", scale = x_scale), y = enc_y(bnd))
        if (!is.null(col_enc)) tk_enc$color <- col_enc
        add_layer(
          jaspGraphsNg::vl_chart(summary_df) |>
            jaspGraphsNg::vl_mark_tick(thickness = 1.6 * rel_data, size = 10, orient = "horizontal", clip = TRUE),
          tk_enc
        )
      }
    }

    if (n_x >= 2L) {
      ln_enc <- list(x = enc_x("x_pos"), y = enc_y("mean"), order = jaspGraphsNg::vl_q("x_pos"))
      if (!is.null(col_enc))  ln_enc$color <- col_enc
      if (!is.null(dash_enc)) ln_enc$strokeDash <- dash_enc
      if (has_trace && is.null(col_enc) && is.null(dash_enc)) ln_enc$detail <- jaspGraphsNg::vl_n("t_lbl")
      add_layer(jaspGraphsNg::vl_chart(summary_df) |> jaspGraphsNg::vl_mark_line(strokeWidth = 2.0 * rel_data, clip = TRUE), ln_enc)
    }

    fg_tt <- list(
      jaspGraphsNg::vl_tooltip("x_lbl:N", title = x_title),
      jaspGraphsNg::vl_tooltip("mean:Q", format = ".3f", title = "Mean")
    )
    if (has_trace) fg_tt <- c(list(fg_tt[[1L]], jaspGraphsNg::vl_tooltip("t_lbl:N", title = trace_title)), fg_tt[2L])
    if (show_ci) {
      fg_tt <- c(fg_tt, list(
        jaspGraphsNg::vl_tooltip("lo:Q", format = ".3f", title = "Lower"),
        jaspGraphsNg::vl_tooltip("hi:Q", format = ".3f", title = "Upper")
      ))
    }
    pt_enc <- list(x = enc_x("x_pos"), y = enc_y("mean"), tooltip = fg_tt)
    if (!is.null(col_enc))   pt_enc$color <- col_enc
    if (!is.null(shape_enc)) pt_enc$shape <- shape_enc
    add_layer(jaspGraphsNg::vl_chart(summary_df) |> jaspGraphsNg::vl_mark_point(filled = TRUE, size = 80 * rel_data, clip = TRUE), pt_enc)
  }

  spec <- jaspGraphsNg::vl_layer(layers)
  resolve_sc <- list()
  resolve_lg <- list()
  if (use_color) { resolve_sc$color <- "shared";      resolve_lg$color <- "shared" }
  if (use_shape) { resolve_sc$shape <- "shared";      resolve_lg$shape <- "shared" }
  if (use_dash)  { resolve_sc$strokeDash <- "shared"; resolve_lg$strokeDash <- "shared" }
  if (length(resolve_sc) > 0L) spec <- do.call(jaspGraphsNg::vl_resolve_scale, c(list(spec), resolve_sc))
  if (length(resolve_lg) > 0L) spec <- do.call(jaspGraphsNg::vl_resolve_legend, c(list(spec), resolve_lg))

  spec |> jaspGraphsNg::vl_properties(
    width  = as.integer(max(320L, min(900L, opts$plot_width))),
    height = as.integer(max(240L, min(700L, opts$plot_height)))
  )
}

.mm_emit_effects_plots <- function(report, prep, opts, model_emm_df = NULL) {
  x_orig     <- .mm_parse_var_list(opts$plot_horizontal_axis)
  trace_orig <- .mm_parse_var_list(opts$plot_separate_lines)
  panel_orig <- .mm_parse_var_list(opts$plot_separate_plots)
  bg_orig    <- .mm_parse_var_list(opts$plot_background_data)

  x_safe     <- unname(prep$orig_to_safe[x_orig[x_orig %in% names(prep$orig_to_safe)]])
  trace_safe <- unname(prep$orig_to_safe[trace_orig[trace_orig %in% names(prep$orig_to_safe)]])
  panel_safe <- unname(prep$orig_to_safe[panel_orig[panel_orig %in% names(prep$orig_to_safe)]])
  bg_safe    <- unname(prep$orig_to_safe[bg_orig[bg_orig %in% names(prep$orig_to_safe)]])

  if (length(x_safe) == 0L) return(invisible(NULL))

  if (length(bg_safe) == 0L) {
    report$callout(
      id      = "plots/callout_missing_bg",
      title   = "Plot",
      content = "At least one random effects grouping factor needs to be selected in field 'Background data show'.",
      level   = "warning"
    )
    return(invisible(NULL))
  }
  if (!isTRUE(opts$plot_levels_by_color) && !isTRUE(opts$plot_levels_by_shape) &&
      !isTRUE(opts$plot_levels_by_linetype) && !isTRUE(opts$plot_levels_by_fill)) {
    report$callout(
      id      = "plots/callout_distinguish",
      title   = "Plot",
      content = "Factor levels need to be distinguished by at least one feature. Please check one of the 'Distinguish factor levels' options.",
      level   = "warning"
    )
    return(invisible(NULL))
  }

  df <- prep$df_safe
  if (identical(opts$plot_background_element, "violin") &&
      length(bg_safe) == 1L && length(unique(df[[bg_safe]])) < 3L) {
    report$callout(
      id      = "plots/callout_violin",
      title   = "Plot",
      content = "Violin geom requires that the random effects grouping factor has at least 3 levels.",
      level   = "warning"
    )
    return(invisible(NULL))
  }

  # Aggregate background data per (bg_safe, panel_safe, x_safe, trace_safe)
  x_comb     <- .mm_combine_factor_cols(df, x_safe)
  trace_comb <- if (length(trace_safe) > 0L) .mm_combine_factor_cols(df, trace_safe) else list(vals = rep("__single__", nrow(df)), levels = character(0))
  panel_comb <- if (length(panel_safe) > 0L) .mm_combine_factor_cols(df, panel_safe) else list(vals = rep("__all__", nrow(df)), levels = "__all__")
  bg_comb    <- .mm_combine_factor_cols(df, bg_safe)

  agg_key <- paste(bg_comb$vals, panel_comb$vals, x_comb$vals, trace_comb$vals, sep = "\x1f")
  grp_idx <- split(seq_len(nrow(df)), agg_key)
  bg_df <- do.call(rbind, lapply(grp_idx, function(ii) {
    data.frame(
      `_row_id` = as.integer(prep$rids[ii[1L]]),
      bg_id     = bg_comb$vals[ii[1L]],
      p_lbl     = panel_comb$vals[ii[1L]],
      x_lbl     = x_comb$vals[ii[1L]],
      t_lbl     = trace_comb$vals[ii[1L]],
      y_val     = jaspStatsNg::js_safe_mean(df$y[ii]),
      check.names = FALSE,
      stringsAsFactors = FALSE
    )
  }))

  join_disp <- function(cols) {
    if (length(cols) == 0L) return("")
    paste(vapply(cols, function(s) prep$safe_to_display[[s]] %||% s, character(1L)), collapse = " \u273B ")
  }
  x_title     <- join_disp(x_safe)
  y_title     <- prep$safe_to_display[["y"]] %||% "y"
  trace_title <- join_disp(trace_safe)
  panel_title <- join_disp(panel_safe)

  ci_pct <- round(100 * opts$plot_ci_level, 1)
  y_axis_lbl <- if (!identical(opts$plot_ci_type, "none")) sprintf("%s (%s%% CI)", y_title, ci_pct) else y_title
  plt_w <- as.integer(max(320L, min(900L, opts$plot_width)))
  plt_h <- as.integer(max(240L, min(700L, opts$plot_height)))

  est_rows_all <- list()
  for (pi in seq_along(panel_comb$levels)) {
    jaspNg::jasp_check_cancelled()
    pv <- panel_comb$levels[pi]
    bg_slice <- bg_df[bg_df$p_lbl == pv, , drop = FALSE]
    sum_df <- .mm_compute_cell_summary(
      bg_df        = bg_slice,
      x_lvls       = x_comb$levels,
      t_lvls       = trace_comb$levels,
      ci_type      = opts$plot_ci_type,
      ci_level     = opts$plot_ci_level,
      model_emm_df = model_emm_df,
      x_cols       = x_safe,
      t_cols       = trace_safe,
      p_cols       = panel_safe,
      panel_vals   = pv
    )
    spec <- .mm_single_effects_vl_spec(
      bg_slice    = bg_slice,
      summary_df  = sum_df,
      x_lvls      = x_comb$levels,
      t_lvls      = trace_comb$levels,
      x_title     = x_title,
      y_title     = y_axis_lbl,
      trace_title = trace_title,
      opts        = opts
    )
    title_str <- if (length(panel_safe) > 0L) {
      sprintf("Effects Plot \u2014 %s (%s: %s)", y_title, panel_title, pv)
    } else {
      sprintf("Effects Plot \u2014 %s", y_title)
    }
    report$plot(id = paste0("plots/effects_", pi), title = title_str, spec = spec, width = plt_w, height = plt_h)

    if (isTRUE(opts$plot_estimates_table) && nrow(sum_df) > 0L) {
      for (ri in seq_len(nrow(sum_df))) {
        row_obj <- list(x_col = jaspNg::jasp_cell_str(sum_df$x_lbl[ri], default = ""))
        if (length(trace_safe) > 0L) row_obj$t_col <- jaspNg::jasp_cell_str(sum_df$t_lbl[ri], default = "")
        if (length(panel_safe) > 0L) row_obj$p_col <- jaspNg::jasp_cell_str(pv, default = "")
        row_obj$mean <- jaspNg::jasp_cell_num(sum_df$mean[ri])
        if (!identical(opts$plot_ci_type, "none")) {
          row_obj$lowerCI <- jaspNg::jasp_cell_num(sum_df$lo[ri])
          row_obj$upperCI <- jaspNg::jasp_cell_num(sum_df$hi[ri])
        }
        est_rows_all[[length(est_rows_all) + 1L]] <- row_obj
      }
    }
  }

  if (isTRUE(opts$plot_estimates_table) && length(est_rows_all) > 0L) {
    ecols <- list(jaspNg::jasp_col("x_col", x_title, "string"))
    if (length(trace_safe) > 0L) ecols[[length(ecols) + 1L]] <- jaspNg::jasp_col("t_col", trace_title, "string")
    if (length(panel_safe) > 0L) ecols[[length(ecols) + 1L]] <- jaspNg::jasp_col("p_col", panel_title, "string")
    ecols[[length(ecols) + 1L]] <- jaspNg::jasp_col("mean", "Mean", "number")
    if (!identical(opts$plot_ci_type, "none")) {
      ot <- sprintf("%s%% CI", ci_pct)
      ecols <- c(ecols, list(
        jaspNg::jasp_col("lowerCI", "Lower", "number", overtitle = ot),
        jaspNg::jasp_col("upperCI", "Upper", "number", overtitle = ot)
      ))
    }
    report$table(
      id      = "plots/estimates_table",
      title   = if (identical(opts$plot_ci_type, "none")) "Estimated Means" else "Estimated Means and Confidence Intervals",
      columns = ecols,
      rows    = est_rows_all
    )
  }
}

# ---- Bayesian MCMC Diagnostics Plots ----

.mm_format_stanova_param_title <- function(param_raw, safe_vars, safe_to_display) {
  if (identical(param_raw, "(Intercept)") || identical(param_raw, "Intercept")) return("Intercept")
  parts <- trimws(strsplit(as.character(param_raw), ",", fixed = TRUE)[[1L]])
  ord_vars <- safe_vars[order(nchar(safe_vars), decreasing = TRUE)]
  cleaned <- vapply(parts, function(p) {
    for (sv in ord_vars) {
      pref <- paste0(sv, " ")
      if (startsWith(p, pref)) {
        lvl <- trimws(substring(p, nchar(pref) + 1L))
        return(sprintf("%s (%s)", safe_to_display[[sv]] %||% sv, lvl))
      }
      if (identical(p, sv)) return(safe_to_display[[sv]] %||% sv)
    }
    p
  }, character(1L))
  paste(cleaned, collapse = " \u273B ")
}

.mm_emit_diagnostic_plots <- function(report, samples_arr, prep, opts) {
  h_entries <- jaspNg::jasp_parse_model_terms(opts$mcmc_diagnostics_horizontal, include_nuisance = FALSE)
  v_entries <- jaspNg::jasp_parse_model_terms(opts$mcmc_diagnostics_vertical, include_nuisance = FALSE)
  if (length(h_entries) == 0L) return(invisible(NULL))

  dtype <- opts$mcmc_diagnostics_type
  if (identical(dtype, "scatterplot") && length(v_entries) == 0L) return(invisible(NULL))

  avail <- names(samples_arr)
  h_key <- .mm_canon_term_lookup(h_entries[[1L]], prep$orig_to_safe, avail)
  if (is.null(h_key)) return(invisible(NULL))

  arr1 <- samples_arr[[h_key]]
  n_iter <- dim(arr1)[1L]
  n_par1 <- dim(arr1)[2L]
  n_ch   <- dim(arr1)[3L]
  pnames1 <- dimnames(arr1)$Parameter %||% paste0(h_key, "_", seq_len(n_par1))

  if (identical(dtype, "scatterplot")) {
    v_key <- .mm_canon_term_lookup(v_entries[[1L]], prep$orig_to_safe, avail)
    if (is.null(v_key)) return(invisible(NULL))
    arr2 <- samples_arr[[v_key]]
    n_par2 <- dim(arr2)[2L]
    pnames2 <- dimnames(arr2)$Parameter %||% paste0(v_key, "_", seq_len(n_par2))
    chain_lvls <- paste("Chain", seq_len(n_ch))
    chain_grp  <- factor(rep(chain_lvls, each = n_iter), levels = chain_lvls)

    nodes <- list()
    idx <- 0L
    for (i in seq_len(n_par1)) {
      for (j in seq_len(n_par2)) {
        jaspNg::jasp_check_cancelled()
        idx <- idx + 1L
        lbl1 <- .mm_format_stanova_param_title(pnames1[i], prep$fixed_vars_safe, prep$safe_to_display)
        lbl2 <- .mm_format_stanova_param_title(pnames2[j], prep$fixed_vars_safe, prep$safe_to_display)
        spec <- jaspGraphsNg::jg_scatter(
          x           = as.numeric(arr1[, i, ]),
          y           = as.numeric(arr2[, j, ]),
          groups      = chain_grp,
          group_order = chain_lvls,
          x_label     = lbl1,
          y_label     = lbl2,
          group_label = "Chain",
          selectable  = FALSE,
          show_legend = TRUE,
          width       = 420L,
          height      = 300L
        )
        nodes[[idx]] <- jaspNg::jasp_report()$plot(
          id = paste0("diagnostics/plot_", idx),
          title = sprintf("%s by %s", lbl1, lbl2),
          spec = spec, width = 420L, height = 300L
        )
      }
    }
    if (length(nodes) > 0L) report$section("diagnostics", "Sampling diagnostics", nodes)
    return(invisible(NULL))
  }

  nodes <- list()
  for (i in seq_len(n_par1)) {
    jaspNg::jasp_check_cancelled()
    lbl <- .mm_format_stanova_param_title(pnames1[i], prep$fixed_vars_safe, prep$safe_to_display)
    mat <- matrix(arr1[, i, ], nrow = n_iter, ncol = n_ch)

    spec <- switch(
      dtype,
      traceplot = jaspGraphsNg::jg_trace_plot(
        chains          = mat,
        parameter_label = lbl,
        x_label         = "Iteration",
        width           = 440L,
        height          = 280L
      ),
      histogram = {
        vals <- as.numeric(mat)
        vals <- vals[is.finite(vals)]
        sd_v <- if (length(vals) >= 2L) jaspStatsNg::js_safe_std(vals) else 0.0
        brks <- if (length(vals) >= 2L && is.finite(sd_v) && sd_v > 0) {
          jaspGraphsNg::jg_histogram_bin_edges(vals)$edges
        } else {
          NULL
        }
        jaspGraphsNg::jg_histogram(values = vals, breaks = brks, x_label = lbl, width = 420L, height = 280L)
      },
      density = jaspGraphsNg::jg_mcmc_density(
        chains          = mat,
        parameter_label = lbl,
        width           = 420L,
        height          = 280L
      ),
      jaspGraphsNg::jg_mcmc_autocorr(
        chains          = mat,
        parameter_label = lbl,
        max_lag         = 30L,
        width           = 420L,
        height          = 280L
      )
    )

    nodes[[i]] <- jaspNg::jasp_report()$plot(
      id     = paste0("diagnostics/plot_", i),
      title  = lbl,
      spec   = spec,
      width  = 440L,
      height = 300L
    )
  }

  if (length(nodes) > 0L) report$section("diagnostics", "Sampling diagnostics", nodes)
}
