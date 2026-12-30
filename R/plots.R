# Native theme-free Vega-Lite v6 plots for `jaspMixedModelsNg` via `jaspGraphsNg`.

.mm_canon_term_lookup <- function(comps, orig_to_safe, available_keys) {
  sv <- unname(orig_to_safe[comps[comps %in% names(orig_to_safe)]])
  if (length(sv) == 0L) return(NULL)
  cand <- paste(sv, collapse = ":")
  if (cand %in% available_keys) return(cand)
  # Match regardless of interaction component order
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
    lvls <- jaspNg::jasp_factor_levels(v, observed_only = TRUE)
    return(list(vals = as.character(v), levels = lvls))
  }
  parts <- lapply(cols, function(c) as.character(df[[c]]))
  comb <- do.call(paste, c(parts, list(sep = " / ")))
  lvl_list <- lapply(cols, function(c) jaspNg::jasp_factor_levels(df[[c]], observed_only = TRUE))
  grid <- do.call(expand.grid, c(rev(lvl_list), list(stringsAsFactors = FALSE)))
  grid <- grid[, rev(seq_len(ncol(grid))), drop = FALSE]
  lvls <- do.call(paste, c(as.list(grid), list(sep = " / ")))
  lvls <- lvls[lvls %in% unique(comb)]
  list(vals = comb, levels = lvls)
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
    subj_means <- tapply(bg_df$y_val, bg_df$bg_id, mean, na.rm = TRUE)
    grand_mean <- mean(bg_df$y_val, na.rm = TRUE)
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
      if ((ci_type %in% c("model", "none")) && !is.null(model_emm_df)) {
        m_mask <- rep(TRUE, nrow(model_emm_df))
        # Match panel, x, trace columns
        if (length(p_cols) > 0L) {
          p_comb <- .mm_combine_factor_cols(model_emm_df, p_cols)$vals
          m_mask <- m_mask & (p_comb == panel_vals)
        }
        x_comb <- .mm_combine_factor_cols(model_emm_df, x_cols)$vals
        m_mask <- m_mask & (x_comb == xv)
        if (has_trace) {
          t_comb <- .mm_combine_factor_cols(model_emm_df, t_cols)$vals
          m_mask <- m_mask & (t_comb == tv)
        }
        hit <- model_emm_df[m_mask, , drop = FALSE]
        if (nrow(hit) > 0L) {
          est <- mean(hit$estimate, na.rm = TRUE)
          if (identical(ci_type, "model")) {
            lo  <- mean(hit$lower, na.rm = TRUE)
            hi  <- mean(hit$upper, na.rm = TRUE)
          }
        }
      } else if (n > 0L) {
        est <- mean(sub$y_val, na.rm = TRUE)
        if (!identical(ci_type, "none") && n > 1L) {
          vals_for_se <- if (identical(ci_type, "within")) sub$y_adj else sub$y_val
          s <- jaspStatsNg::js_safe_std(vals_for_se) * morey_mult
          se <- s / sqrt(n)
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

  col_enc <- if (use_color) {
    jaspGraphsNg::vl_n("t_lbl", title = trace_title, sort = t_lvls, legend = make_leg())
  } else {
    NULL
  }
  shape_enc <- if (use_shape) {
    jaspGraphsNg::vl_n("t_lbl", title = trace_title, sort = t_lvls, legend = make_leg())
  } else {
    NULL
  }
  dash_enc <- if (use_dash) {
    jaspGraphsNg::vl_n("t_lbl", title = trace_title, sort = t_lvls, legend = make_leg())
  } else {
    NULL
  }

  calc_x_pos <- function(xv, tv) {
    xi <- match(xv, x_lvls) - 1.0
    if (!has_trace || n_t <= 1L) return(xi)
    ti <- match(tv, t_lvls) - 1.0
    off <- ((ti / (n_t - 1.0)) - 0.5) * dodge_w
    xi + off
  }

  tick_vals <- seq.int(0L, n_x - 1L)
  label_expr <- jaspGraphsNg::jg_build_label_expr(x_lvls)
  x_axis  <- jaspGraphsNg::vl_axis(values = tick_vals, labelExpr = label_expr, grid = FALSE, title = x_title)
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

  # 1. Background element layer(s)
  if (nrow(bg_slice) > 0L) {
    bg_slice$x_base <- vapply(seq_len(nrow(bg_slice)), function(i) {
      calc_x_pos(bg_slice$x_lbl[i], bg_slice$t_lbl[i])
    }, numeric(1L))
    cell_span <- if (has_trace && n_t > 1L) max(0.08, dodge_w / (n_t * 1.4)) else 0.18

    if (elem %in% c("violin", "boxplot", "boxjitter")) {
      # Compute per-cell stats
      box_parts <- list()
      vio_parts <- list()
      out_parts <- list()
      for (xv in x_lvls) {
        ts <- if (has_trace) t_lvls else "__single__"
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
            hw <- cell_span * min(1.2, max(0.3, as.numeric(opts$plot_element_width)))
            sc <- (d$y / pk) * hw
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
            hw <- cell_span * 0.75 * min(1.2, max(0.3, as.numeric(opts$plot_element_width)))
            box_parts[[length(box_parts) + 1L]] <- data.frame(
              x_lbl = xv, t_lbl = tv, x = xp, x_lo = xp - hw, x_hi = xp + hw,
              cap_lo = xp - hw * 0.5, cap_hi = xp + hw * 0.5,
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
        layers[[length(layers) + 1L]] <- do.call(
          jaspGraphsNg::vl_encode,
          c(list(jaspGraphsNg::vl_chart(vdf) |>
                   jaspGraphsNg::vl_mark_area(orient = "horizontal", opacity = alpha_val * 0.55, strokeWidth = 1.0, clip = TRUE)),
            v_enc)
        )
      }
      if (length(box_parts) > 0L) {
        bdf <- do.call(rbind, box_parts)
        w_enc <- list(x = enc_x("x"), y = enc_y("w_lo"), y2 = jaspGraphsNg::vl_field("w_hi"))
        if (!is.null(col_enc)) w_enc$color <- col_enc
        layers[[length(layers) + 1L]] <- do.call(
          jaspGraphsNg::vl_encode,
          c(list(jaspGraphsNg::vl_chart(bdf) |> jaspGraphsNg::vl_mark_rule(strokeWidth = 1.2, opacity = alpha_val)), w_enc)
        )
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
        layers[[length(layers) + 1L]] <- do.call(
          jaspGraphsNg::vl_encode,
          c(list(jaspGraphsNg::vl_chart(bdf) |> jaspGraphsNg::vl_mark_rect(opacity = alpha_val * 0.7, strokeWidth = 1.0)), r_enc)
        )
        m_enc <- list(x = jaspGraphsNg::vl_q("x_lo", scale = x_scale), x2 = jaspGraphsNg::vl_field("x_hi"), y = enc_y("median"))
        layers[[length(layers) + 1L]] <- do.call(
          jaspGraphsNg::vl_encode,
          c(list(jaspGraphsNg::vl_chart(bdf) |> jaspGraphsNg::vl_mark_rule(strokeWidth = 2.0)), m_enc)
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
        layers[[length(layers) + 1L]] <- do.call(
          jaspGraphsNg::vl_encode,
          c(list(jaspGraphsNg::vl_chart(odf) |> jaspGraphsNg::vl_mark_circle(clip = TRUE)), o_enc)
        ) |> jaspGraphsNg::vl_params(jaspGraphsNg::vl_select_points("jasp_select", fields = "_row_id", toggle = TRUE))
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
      layers[[length(layers) + 1L]] <- do.call(
        jaspGraphsNg::vl_encode,
        c(list(jaspGraphsNg::vl_chart(jdf) |> jaspGraphsNg::vl_mark_point(filled = TRUE, strokeWidth = 0.4, clip = TRUE)), j_enc)
      ) |> jaspGraphsNg::vl_params(jaspGraphsNg::vl_select_points("jasp_select", fields = "_row_id", toggle = TRUE))
    }

    if (identical(elem, "count")) {
      cdf <- bg_slice
      cdf$y_round <- round(cdf$y_val, 4)
      cdf$key <- paste(cdf$x_lbl, cdf$t_lbl, cdf$y_round, sep = "|")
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
      layers[[length(layers) + 1L]] <- do.call(
        jaspGraphsNg::vl_encode,
        c(list(jaspGraphsNg::vl_chart(uniq_df) |> jaspGraphsNg::vl_mark_point(filled = TRUE, opacity = alpha_val, clip = TRUE)), c_enc)
      )
    }
  }

  # 2. Foreground means, error bars, and connecting lines
  if (nrow(summary_df) > 0L) {
    summary_df$x_pos <- vapply(seq_len(nrow(summary_df)), function(i) {
      calc_x_pos(summary_df$x_lbl[i], summary_df$t_lbl[i])
    }, numeric(1L))

    if (show_ci) {
      eb_enc <- list(
        x = enc_x("x_pos"), y = enc_y("lo"), y2 = jaspGraphsNg::vl_field("hi")
      )
      if (!is.null(col_enc)) eb_enc$color <- col_enc
      layers[[length(layers) + 1L]] <- do.call(
        jaspGraphsNg::vl_encode,
        c(list(jaspGraphsNg::vl_chart(summary_df) |> jaspGraphsNg::vl_mark_rule(strokeWidth = 1.6 * rel_data)), eb_enc)
      )
      for (bnd in c("lo", "hi")) {
        tk_enc <- list(x = jaspGraphsNg::vl_q("x_pos", scale = x_scale), y = enc_y(bnd))
        if (!is.null(col_enc)) tk_enc$color <- col_enc
        layers[[length(layers) + 1L]] <- do.call(
          jaspGraphsNg::vl_encode,
          c(list(jaspGraphsNg::vl_chart(summary_df) |>
                   jaspGraphsNg::vl_mark_tick(thickness = 1.6 * rel_data, size = 10, orient = "horizontal")), tk_enc)
        )
      }
    }

    if (n_x >= 2L) {
      ln_enc <- list(
        x = enc_x("x_pos"), y = enc_y("mean"),
        order = jaspGraphsNg::vl_q("x_pos")
      )
      if (!is.null(col_enc))  ln_enc$color <- col_enc
      if (!is.null(dash_enc)) ln_enc$strokeDash <- dash_enc
      if (has_trace && is.null(col_enc) && is.null(dash_enc)) {
        ln_enc$detail <- jaspGraphsNg::vl_n("t_lbl")
      }
      layers[[length(layers) + 1L]] <- do.call(
        jaspGraphsNg::vl_encode,
        c(list(jaspGraphsNg::vl_chart(summary_df) |> jaspGraphsNg::vl_mark_line(strokeWidth = 2.0 * rel_data, clip = TRUE)), ln_enc)
      )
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
    layers[[length(layers) + 1L]] <- do.call(
      jaspGraphsNg::vl_encode,
      c(list(jaspGraphsNg::vl_chart(summary_df) |>
               jaspGraphsNg::vl_mark_point(filled = TRUE, size = 80 * rel_data, clip = TRUE)), pt_enc)
    )
  }

  spec <- jaspGraphsNg::vl_layer(layers)
  resolve_sc <- list()
  resolve_lg <- list()
  if (use_color)  { resolve_sc$color <- "shared";      resolve_lg$color <- "shared" }
  if (use_shape)  { resolve_sc$shape <- "shared";      resolve_lg$shape <- "shared" }
  if (use_dash)   { resolve_sc$strokeDash <- "shared"; resolve_lg$strokeDash <- "shared" }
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
  bg_rows <- lapply(grp_idx, function(ii) {
    data.frame(
      `_row_id` = as.integer(prep$rids[ii[1L]]),
      bg_id     = bg_comb$vals[ii[1L]],
      p_lbl     = panel_comb$vals[ii[1L]],
      x_lbl     = x_comb$vals[ii[1L]],
      t_lbl     = trace_comb$vals[ii[1L]],
      y_val     = mean(df$y[ii], na.rm = TRUE),
      check.names = FALSE,
      stringsAsFactors = FALSE
    )
  })
  bg_df <- do.call(rbind, bg_rows)

  x_title     <- paste(vapply(x_safe, function(s) prep$safe_to_display[[s]] %||% s, character(1L)), collapse = " \u273B ")
  y_title     <- prep$safe_to_display[["y"]] %||% "y"
  trace_title <- if (length(trace_safe) > 0L) {
    paste(vapply(trace_safe, function(s) prep$safe_to_display[[s]] %||% s, character(1L)), collapse = " \u273B ")
  } else ""
  panel_title <- if (length(panel_safe) > 0L) {
    paste(vapply(panel_safe, function(s) prep$safe_to_display[[s]] %||% s, character(1L)), collapse = " \u273B ")
  } else ""

  ci_pct <- round(100 * opts$plot_ci_level, 1)
  y_axis_lbl <- if (!identical(opts$plot_ci_type, "none")) {
    sprintf("%s (%s%% CI)", y_title, ci_pct)
  } else y_title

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
    report$plot(
      id     = paste0("plots/effects_", pi),
      title  = title_str,
      spec   = spec,
      width  = as.integer(max(320L, min(900L, opts$plot_width))),
      height = as.integer(max(240L, min(700L, opts$plot_height)))
    )

    if (isTRUE(opts$plot_estimates_table) && nrow(sum_df) > 0L) {
      for (ri in seq_len(nrow(sum_df))) {
        row_obj <- list(x_col = sum_df$x_lbl[ri])
        if (length(trace_safe) > 0L) row_obj$t_col <- sum_df$t_lbl[ri]
        if (length(panel_safe) > 0L) row_obj$p_col <- pv
        row_obj$mean <- as.numeric(sum_df$mean[ri])
        if (!identical(opts$plot_ci_type, "none")) {
          row_obj$lowerCI <- as.numeric(sum_df$lo[ri])
          row_obj$upperCI <- as.numeric(sum_df$hi[ri])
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
      if (identical(p, sv)) {
        return(safe_to_display[[sv]] %||% sv)
      }
    }
    p
  }, character(1L))
  paste(cleaned, collapse = " \u273B ")
}

.mm_emit_diagnostic_plots <- function(report, samples_arr, prep, opts) {
  h_entries <- .mm_parse_term_entries(opts$mcmc_diagnostics_horizontal)
  v_entries <- .mm_parse_term_entries(opts$mcmc_diagnostics_vertical)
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

    nodes <- list()
    idx <- 0L
    for (i in seq_len(n_par1)) {
      for (j in seq_len(n_par2)) {
        jaspNg::jasp_check_cancelled()
        idx <- idx + 1L
        lbl1 <- .mm_format_stanova_param_title(pnames1[i], prep$fixed_vars_safe, prep$safe_to_display)
        lbl2 <- .mm_format_stanova_param_title(pnames2[j], prep$fixed_vars_safe, prep$safe_to_display)
        df <- data.frame(
          x = as.numeric(arr1[, i, ]),
          y = as.numeric(arr2[, j, ]),
          chain = factor(rep(paste("Chain", seq_len(n_ch)), each = n_iter)),
          stringsAsFactors = FALSE
        )
        spec <- jaspGraphsNg::vl_chart(df) |>
          jaspGraphsNg::vl_mark_circle(size = 34, opacity = 0.6, clip = TRUE) |>
          jaspGraphsNg::vl_encode(
            x = jaspGraphsNg::vl_q("x", title = lbl1, scale = jaspGraphsNg::vl_scale(zero = FALSE)),
            y = jaspGraphsNg::vl_q("y", title = lbl2, scale = jaspGraphsNg::vl_scale(zero = FALSE)),
            color = jaspGraphsNg::vl_n("chain", title = "Chain", legend = jaspGraphsNg::vl_legend(title = "Chain")),
            tooltip = list(
              jaspGraphsNg::vl_tooltip("chain:N", title = "Chain"),
              jaspGraphsNg::vl_tooltip("x:Q", format = ".3f", title = lbl1),
              jaspGraphsNg::vl_tooltip("y:Q", format = ".3f", title = lbl2)
            )
          ) |>
          jaspGraphsNg::vl_properties(width = 420L, height = 300L)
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

    spec <- if (identical(dtype, "traceplot")) {
      jaspGraphsNg::jg_trace_plot(
        chains          = mat,
        parameter_label = lbl,
        x_label         = "Iteration",
        width           = 440L,
        height          = 280L
      )
    } else if (identical(dtype, "histogram")) {
      vals <- as.numeric(mat)
      vals <- vals[is.finite(vals)]
      brks <- if (length(vals) >= 2L && stats::sd(vals) > 0) {
        jaspGraphsNg::jg_histogram_bin_edges(vals)$edges
      } else {
        NULL
      }
      jaspGraphsNg::jg_histogram(values = vals, breaks = brks, x_label = lbl, width = 420L, height = 280L)
    } else if (identical(dtype, "density")) {
      parts <- list()
      for (c_idx in seq_len(n_ch)) {
        cv <- mat[, c_idx]
        cv <- cv[is.finite(cv)]
        if (length(cv) >= 2L && (max(cv) - min(cv)) > 0) {
          d <- jaspGraphsNg::jg_fft_kde(cv, n_grid = 128L)
          parts[[length(parts) + 1L]] <- data.frame(
            x = as.numeric(d$x),
            density = as.numeric(d$y),
            chain = rep(paste("Chain", c_idx), length(d$x)),
            stringsAsFactors = FALSE
          )
        }
      }
      ddf <- do.call(rbind, parts)
      col_e <- jaspGraphsNg::vl_n("chain", title = "Chain", legend = jaspGraphsNg::vl_legend(title = "Chain"))
      l_area <- jaspGraphsNg::vl_chart(ddf) |>
        jaspGraphsNg::vl_mark_area(opacity = 0.25, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x = jaspGraphsNg::vl_q("x", title = lbl, scale = jaspGraphsNg::vl_scale(zero = FALSE)),
          y = jaspGraphsNg::vl_q("density", title = "Density", stack = NULL),
          color = col_e
        )
      l_line <- jaspGraphsNg::vl_chart(ddf) |>
        jaspGraphsNg::vl_mark_line(strokeWidth = 1.8, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x = jaspGraphsNg::vl_q("x", title = lbl, scale = jaspGraphsNg::vl_scale(zero = FALSE)),
          y = jaspGraphsNg::vl_q("density", title = "Density"),
          color = col_e,
          tooltip = list(
            jaspGraphsNg::vl_tooltip("chain:N", title = "Chain"),
            jaspGraphsNg::vl_tooltip("x:Q", format = ".3f", title = lbl),
            jaspGraphsNg::vl_tooltip("density:Q", format = ".4f", title = "Density")
          )
        )
      jaspGraphsNg::vl_layer(list(l_area, l_line)) |>
        jaspGraphsNg::vl_resolve_scale(color = "shared") |>
        jaspGraphsNg::vl_resolve_legend(color = "shared") |>
        jaspGraphsNg::vl_properties(width = 420L, height = 280L)
    } else {
      # autocorrelation (mean ACF across chains up to lag 30)
      max_lag <- min(30L, max(1L, n_iter - 1L))
      acf_mat <- vapply(seq_len(n_ch), function(c_idx) {
        cv <- mat[, c_idx]
        if (stats::sd(cv) == 0) return(rep(0, max_lag + 1L))
        as.numeric(stats::acf(cv, lag.max = max_lag, plot = FALSE)$acf)
      }, numeric(max_lag + 1L))
      if (!is.matrix(acf_mat)) acf_mat <- matrix(acf_mat, ncol = n_ch)
      adf <- data.frame(
        lag = seq.int(0L, max_lag),
        ac  = rowMeans(acf_mat, na.rm = TRUE),
        stringsAsFactors = FALSE
      )
      jaspGraphsNg::vl_chart(adf) |>
        jaspGraphsNg::vl_mark_bar() |>
        jaspGraphsNg::vl_encode(
          x = jaspGraphsNg::vl_o("lag", title = "Lag"),
          y = jaspGraphsNg::vl_q("ac", title = "Avg. autocorrelation"),
          tooltip = list(
            jaspGraphsNg::vl_tooltip("lag:O", title = "Lag"),
            jaspGraphsNg::vl_tooltip("ac:Q", format = ".3f", title = "Avg. autocorrelation")
          )
        ) |>
        jaspGraphsNg::vl_properties(width = 420L, height = 280L)
    }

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
