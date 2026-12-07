# Internal helpers for fixest models (feols and fepois) in mediate()

is_fixest_feols <- function(m) {
  inherits(m, "fixest") && identical(m$method, "feols")
}

is_fixest_fepois <- function(m) {
  inherits(m, "fixest") && identical(m$method, "fepois")
}

fixest_split_colon <- function(x) {
  trimws(gsub("`", "", strsplit(as.character(x), "(?<!:):(?!:)", perl = TRUE)[[1L]]))
}

fixest_part_base_var <- function(p) {
  sub("TRUE$", "", sub("::.*$", "", p))
}

fixest_has_panel_lag <- function(m) {
  inherits(m, "fixest") &&
    !is.null(m$fml_all$linear) &&
    length(m$fml_all$linear) >= 3L &&
    any(c("l", "f") %in% all.names(m$fml_all$linear[[3L]], functions = TRUE))
}

fixest_panel_id_vars <- function(m, orig_df = NULL) {
  call_env <- if (is.environment(m$call_env)) m$call_env else baseenv()
  pid <- NULL
  if (!is.null(m$call$panel.id)) {
    pid <- tryCatch(eval(m$call$panel.id, envir = call_env), error = function(e) NULL)
  }
  if (is.null(pid) && !is.null(m$panel.id)) {
    pid <- m$panel.id
  }
  if (is.null(pid) && !is.null(orig_df)) {
    pinfo <- attr(orig_df, "panel_info")
    if (!is.null(pinfo$panel_id)) pid <- pinfo$panel_id
  }
  if (is.null(pid)) {
    stop("could not determine panel.id variables for fixest model with l()/f() operators",
         call. = FALSE)
  }
  if (inherits(pid, "formula")) {
    all.vars(pid)
  } else if (is.character(pid)) {
    if (length(pid) == 1L && grepl(",", pid, fixed = TRUE)) {
      trimws(strsplit(pid, ",", fixed = TRUE)[[1L]])
    } else {
      trimws(pid)
    }
  } else {
    all.vars(pid)
  }
}

fixest_lag_source_rows <- function(m, orig_panel_y, k_lag) {
  pvars <- fixest_panel_id_vars(m, orig_df = orig_panel_y)
  miss <- setdiff(pvars, names(orig_panel_y))
  if (length(miss) > 0L) {
    stop(sprintf("panel.id variable(s) missing from outcome panel data: %s",
                 paste(miss, collapse = ", ")), call. = FALSE)
  }
  p_df <- orig_panel_y[, pvars, drop = FALSE]
  p_df[[".probe_row"]] <- as.numeric(seq_len(nrow(orig_panel_y)))
  fml_lag <- stats::as.formula(paste(".probe_row ~", paste(pvars, collapse = " + ")))
  as.integer(fixest::lag_fml(fml_lag, k = as.integer(k_lag), data = p_df))
}

fixest_is_tilde_call <- function(expr) {
  inherits(expr, "formula") ||
    (is.call(expr) && identical(as.character(expr[[1L]]), "~"))
}

fixest_parse_treat <- function(treat, m, data_cols, data_df = NULL,
                               require_in_coef = FALSE) {
  if (treat %in% data_cols) {
    return(list(is_interaction = FALSE, raw = treat, parts = treat))
  }
  if (!grepl(":", treat, fixed = TRUE)) {
    stop(sprintf(
      "variable '%s' not found as a column in model data; if '%s' is a transformation, create it as a column in the dataset before fitting",
      treat, treat
    ), call. = FALSE)
  }

  parts_raw <- fixest_split_colon(treat)
  if (length(parts_raw) < 2L && !grepl("::", treat, fixed = TRUE)) {
    stop(sprintf("invalid interaction treatment '%s'", treat), call. = FALSE)
  }

  # Also consider logical-dummy suffix (e.g. higher_tax -> higher_taxTRUE)
  parts_log <- vapply(parts_raw, function(p) {
    if (!is.null(data_df) && p %in% names(data_df) && is.logical(data_df[[p]])) {
      paste0(p, "TRUE")
    } else {
      p
    }
  }, character(1), USE.NAMES = FALSE)

  all_terms <- c(names(stats::coef(m)), if (!is.null(m$collin.var)) m$collin.var else character(0))
  term_parts_list <- lapply(all_terms, fixest_split_colon)

  match_exact <- function(parts) {
    any(vapply(term_parts_list, function(tp) setequal(tp, parts), logical(1)))
  }
  match_sub <- function(parts) {
    any(vapply(term_parts_list, function(tp) all(parts %in% tp), logical(1)))
  }

  chosen <- NULL
  matched <- FALSE
  if (match_exact(parts_raw)) {
    chosen <- parts_raw; matched <- TRUE
  } else if (match_exact(parts_log)) {
    chosen <- parts_log; matched <- TRUE
  } else if (match_sub(parts_raw)) {
    chosen <- parts_raw; matched <- TRUE
  } else if (match_sub(parts_log)) {
    chosen <- parts_log; matched <- TRUE
  }

  if (require_in_coef && !matched) {
    stop(sprintf(
      "interaction treatment '%s' was not found in model coefficients (%s)",
      treat, paste(utils::head(names(stats::coef(m)), 10L), collapse = ", ")
    ), call. = FALSE)
  }

  if (!matched) {
    # Allow pure-mediation outcome model where treat is absent from model.y,
    # provided all base variables exist in data_cols
    base_ok <- vapply(parts_raw, function(p) {
      if (p %in% data_cols) return(TRUE)
      b_i <- sub("::.*$", "", p)
      if (b_i %in% data_cols) return(TRUE)
      if (grepl("TRUE$", p)) {
        b <- sub("TRUE$", "", p)
        return(b %in% data_cols && !is.null(data_df) && is.logical(data_df[[b]]))
      }
      FALSE
    }, logical(1))
    if (!all(base_ok)) {
      stop(sprintf(
        "interaction treatment '%s' references variable(s) not found in model data",
        treat
      ), call. = FALSE)
    }
    chosen <- parts_log
  }

  list(is_interaction = TRUE, raw = treat, parts = chosen)
}

validate_fixest_model <- function(m, role = c("mediator", "outcome"),
                                  treat, mediator = NULL, covariates = NULL) {
  role <- match.arg(role)
  if (inherits(m, "fixest_multi")) {
    stop("fixest_multi objects are not supported; pass a single fixest model (e.g., model[[1]])",
         call. = FALSE)
  }
  if (!inherits(m, "fixest")) {
    return(invisible(NULL))
  }
  if (!requireNamespace("fixest", quietly = TRUE)) {
    stop("package 'fixest' is required for fixest models", call. = FALSE)
  }
  if (!identical(m$method, "feols") && !identical(m$method, "fepois")) {
    stop(sprintf(
      "unsupported fixest method '%s' for %s model; only 'feols' and 'fepois' are supported",
      as.character(m$method), role
    ), call. = FALSE)
  }
  if (isTRUE(m$is_iv) || !is.null(m$fml_all$iv)) {
    stop(sprintf("fixest IV models are not supported for %s model", role),
         call. = FALSE)
  }
  if (!is.null(m$NL.fml)) {
    stop(sprintf("fixest non-linear-in-parameters models are not supported for %s model", role),
         call. = FALSE)
  }
  if (isTRUE(m$lean) && !is.null(m$fixef_vars) && is.null(m$sumFE)) {
    stop(sprintf(
      "fixest %s model with fixed effects cannot be used when fitted with lean = TRUE; refit with lean = FALSE",
      role
    ), call. = FALSE)
  }
  cf <- stats::coef(m)
  if (length(cf) == 0L) {
    stop(sprintf("fixest %s model has no estimated coefficients", role),
         call. = FALSE)
  }

  is_int_treat <- grepl(":", treat, fixed = TRUE)
  fe_vars <- if (!is.null(m$fml_all$fixef)) all.vars(m$fml_all$fixef) else character(0)
  check_vars <- unique(c(
    if (!is_int_treat) treat,
    if (role == "outcome") mediator,
    names(covariates)
  ))
  in_fe <- intersect(check_vars, fe_vars)
  if (length(in_fe) > 0L) {
    stop(sprintf(
      "treatment, mediator, and fixed covariates cannot appear in the fixed-effects part (after |) of a fixest model (found: %s)",
      paste(in_fe, collapse = ", ")
    ), call. = FALSE)
  }

  if (!is.null(m$collin.var) && length(m$collin.var) > 0L) {
    t_parts <- if (is_int_treat) fixest_split_colon(treat) else treat
    dropped_key <- m$collin.var[vapply(m$collin.var, function(cv) {
      cv_parts <- fixest_split_colon(cv)
      cv_vars <- tryCatch(all.vars(str2lang(cv)), error = function(e) cv_parts)
      hit_t <- if (is_int_treat) {
        all(t_parts %in% cv_parts) || all(t_parts %in% cv_vars)
      } else {
        treat %in% cv_vars
      }
      hit_m <- (role == "outcome") && !is.null(mediator) && (mediator %in% cv_vars)
      hit_t || hit_m
    }, logical(1))]
    if (length(dropped_key) > 0L) {
      warning(sprintf(
        "collinearity in %s fixest model removed term(s): %s",
        role, paste(dropped_key, collapse = ", ")
      ), call. = FALSE)
    }
  }

  invisible(NULL)
}

fixest_orig_data_ref <- function(m) {
  d <- tryCatch(
    fixest::fixest_data(m, sample = "original"),
    error = function(e) {
      stop("could not retrieve original data for fixest model: ",
           conditionMessage(e), call. = FALSE)
    }
  )
  if (!is.null(m$nobs_origin) && nrow(d) != m$nobs_origin) {
    stop(sprintf("original data has %d rows, expected %d rows from fixest model",
                 nrow(d), m$nobs_origin), call. = FALSE)
  }
  d
}

fixest_orig_data <- function(m) {
  as.data.frame(fixest_orig_data_ref(m))
}

fixest_needed_cols <- function(m, extra_vars = character(0)) {
  lin_vars <- all.vars(m$fml_all$linear)
  if ("." %in% lin_vars) {
    return(NULL)
  }
  pid_vars <- if (!is.null(m$panel.id) || !is.null(m$call$panel.id)) {
    tryCatch(fixest_panel_id_vars(m), error = function(e) character(0))
  } else {
    character(0)
  }
  cols <- c(
    lin_vars,
    if (!is.null(m$fml_all$fixef)) all.vars(m$fml_all$fixef),
    if (!is.null(m$call$weights)) all.vars(m$call$weights),
    if (!is.null(m$call$offset)) all.vars(m$call$offset),
    pid_vars,
    if (inherits(m$summary_flags$vcov, "formula")) all.vars(m$summary_flags$vcov),
    extra_vars
  )
  unique(cols[nzchar(cols)])
}

fixest_extract_eval_df <- function(orig_ref, rows, cols = NULL) {
  if (is.null(cols)) {
    return(as.data.frame(orig_ref[rows, , drop = FALSE]))
  }
  cols <- intersect(unique(cols), names(orig_ref))
  out <- lapply(stats::setNames(cols, cols), function(v) orig_ref[[v]][rows])
  structure(out, class = "data.frame", row.names = c(NA_integer_, -length(rows)))
}

fixest_single_formula <- function(m) {
  f0 <- tryCatch(eval(m$call$fml, m$call_env), error = function(e) NULL)
  txt <- if (inherits(f0, "formula")) paste(deparse(f0), collapse = " ") else ""
  is_multi <- !nzchar(txt) ||
    grepl("(^|[^A-Za-z0-9._])(sw|sw0|csw|csw0|mvsw)\\(", txt) ||
    (length(f0) >= 2L && grepl("^\\s*c\\(", paste(deparse(f0[[2L]]), collapse = " ")))
  if (!is_multi) {
    return(NULL)
  }
  lin <- paste(deparse(m$fml), collapse = " ")
  lin <- gsub("I\\(([A-Za-z.][A-Za-z0-9._]*\\^[0-9.]+)\\)", "\\1", lin)
  if (!is.null(m$fml_all$fixef)) {
    lin <- paste(lin, "|", paste(deparse(m$fml_all$fixef[[2L]]), collapse = " "))
  }
  env <- if (is.environment(m$call_env)) m$call_env else globalenv()
  stats::as.formula(lin, env = env)
}

fixest_eval_sample <- function(m, orig_data = NULL) {
  act <- as.integer(fixest::obs(m))
  if (!is_fixest_fepois(m) || is.null(m$fixef_removed)) {
    return(list(eval_rows = act, active_pos = seq_along(act), has_sep_zeros = FALSE))
  }

  orig_rm <- tryCatch(eval(m$call$fixef.rm, m$call_env), error = function(e) NULL)
  if (is.null(orig_rm)) {
    orig_rm <- "perfect_fit"
  }
  orig_rm <- match.arg(orig_rm, c("perfect_fit", "infinite_coef", "singletons", "none"))
  if (orig_rm %in% c("singletons", "none")) {
    return(list(eval_rows = act, active_pos = seq_along(act), has_sep_zeros = FALSE))
  }

  pre_rm <- if (identical(orig_rm, "perfect_fit")) "singletons" else "none"
  cl <- m$call
  f1 <- fixest_single_formula(m)
  if (!is.null(f1)) {
    cl$fml <- f1
  }
  if (!is.null(orig_data)) {
    cl$data <- orig_data
  }
  cl$fixef.rm <- pre_rm
  cl$only.env <- TRUE
  cl$notes <- FALSE
  cl$warn <- FALSE

  call_env <- if (is.environment(m$call_env)) m$call_env else parent.frame()
  env <- eval(cl, envir = call_env)

  n0 <- if (!is.null(orig_data)) nrow(orig_data) else m$nobs_origin
  idx <- seq_len(n0)
  for (sel in env$res$obs_selection) {
    idx <- idx[sel]
  }
  active_pos <- match(act, idx)
  if (anyNA(active_pos)) {
    stop("internal error aligning active fepois observations with pre-separation sample",
         call. = FALSE)
  }
  list(
    eval_rows = as.integer(idx),
    active_pos = as.integer(active_pos),
    has_sep_zeros = length(act) < length(idx)
  )
}

fixest_eval_weights <- function(m, orig_data, samp) {
  if (is.null(m$weights)) {
    return(NULL)
  }
  if (!samp$has_sep_zeros) {
    return(as.numeric(m$weights))
  }
  w_expr <- m$call$weights
  call_env <- if (is.environment(m$call_env)) m$call_env else parent.frame()
  if (fixest_is_tilde_call(w_expr)) {
    w_all <- as.numeric(eval(w_expr[[length(w_expr)]], envir = orig_data, enclos = call_env))
  } else {
    w_all <- tryCatch(
      as.numeric(eval(w_expr, envir = orig_data, enclos = call_env)),
      error = function(e) as.numeric(eval(w_expr, envir = call_env))
    )
  }
  if (length(w_all) == 1L) {
    w <- rep(w_all, length(samp$eval_rows))
  } else if (length(w_all) == nrow(orig_data)) {
    w <- w_all[samp$eval_rows]
  } else {
    stop("could not align weights across separated fepois observations", call. = FALSE)
  }
  if (!isTRUE(all.equal(w[samp$active_pos], as.numeric(m$weights), tolerance = 1e-8))) {
    stop("reconstructed weights do not match fixest model weights on active observations",
         call. = FALSE)
  }
  w
}

fixest_eval_offset_col <- function(m, orig_data, samp) {
  if (is.null(m$offset)) {
    return(NULL)
  }
  if (!samp$has_sep_zeros) {
    return(as.numeric(m$offset))
  }
  off_expr <- m$call$offset
  call_env <- if (is.environment(m$call_env)) m$call_env else parent.frame()
  if (fixest_is_tilde_call(off_expr)) {
    off_all <- as.numeric(eval(off_expr[[length(off_expr)]], envir = orig_data, enclos = call_env))
  } else {
    off_all <- tryCatch(
      as.numeric(eval(off_expr, envir = orig_data, enclos = call_env)),
      error = function(e) as.numeric(eval(off_expr, envir = call_env))
    )
  }
  if (length(off_all) == 1L) {
    off <- rep(off_all, length(samp$eval_rows))
  } else if (length(off_all) == nrow(orig_data)) {
    off <- off_all[samp$eval_rows]
  } else {
    stop("could not align offset across separated fepois observations", call. = FALSE)
  }
  off
}

fixest_lhs_values <- function(m, data_eval) {
  call_env <- if (is.environment(m$call_env)) m$call_env else baseenv()
  eval(m$fml_all$linear[[2L]], envir = data_eval, enclos = call_env)
}

fixest_multi_key <- function(df, key_cols) {
  if (length(key_cols) == 1L) {
    as.character(df[[key_cols]])
  } else {
    do.call(paste, c(lapply(key_cols, function(v) as.character(df[[v]])), list(sep = "\r")))
  }
}

fixest_detect_group_keys <- function(model.m, model.y, m.data, y.data,
                                     treat = NULL, mediator = NULL,
                                     group.out = NULL) {
  if (!is.null(group.out)) {
    key_cols <- if (inherits(group.out, "formula")) {
      all.vars(group.out)
    } else {
      as.character(group.out)
    }
    miss_m <- setdiff(key_cols, names(m.data))
    miss_y <- setdiff(key_cols, names(y.data))
    if (length(miss_m) > 0L || length(miss_y) > 0L) {
      stop(sprintf(
        "group.out key column(s) missing from model data (mediator missing: %s; outcome missing: %s)",
        if (length(miss_m)) paste(miss_m, collapse = ", ") else "none",
        if (length(miss_y)) paste(miss_y, collapse = ", ") else "none"
      ), call. = FALSE)
    }
    if (anyDuplicated(fixest_multi_key(m.data, key_cols))) {
      stop(sprintf(
        "group.out columns (%s) do not uniquely identify rows of the mediator model data",
        paste(key_cols, collapse = ", ")
      ), call. = FALSE)
    }
    return(list(key_cols = key_cols, auto = FALSE))
  }

  common_cols <- setdiff(intersect(names(m.data), names(y.data)),
                         c("(weights)", ".fixest_offset"))

  # Priority 1: grouping variables of model.m's fixed effects
  fe_m_cols <- character(0)
  if (inherits(model.m, "fixest") && !is.null(model.m$fixef_vars)) {
    fe_m_cols <- unique(unlist(lapply(model.m$fixef_vars, function(fv) {
      trimws(gsub("`", "", strsplit(fv, "^", fixed = TRUE)[[1L]]))
    })))
    fe_m_cols <- intersect(fe_m_cols, common_cols)
    if (length(fe_m_cols) > 0L && !anyDuplicated(fixest_multi_key(m.data, fe_m_cols))) {
      return(list(key_cols = fe_m_cols, auto = TRUE))
    }
  }

  # Priority 2: panel.id of model.m if provided
  if (inherits(model.m, "fixest") && (!is.null(model.m$call$panel.id) || !is.null(model.m$panel.id))) {
    pid_raw <- tryCatch(fixest_panel_id_vars(model.m), error = function(e) character(0))
    pid <- intersect(pid_raw, common_cols)
    if (length(pid) > 0L && !anyDuplicated(fixest_multi_key(m.data, pid))) {
      return(list(key_cols = pid, auto = TRUE))
    }
  }

  # Priority 3: minimal subset of FE / ID columns shared by model.m and model.y
  exclude <- unique(c(mediator, if (!is.null(treat)) fixest_part_base_var(fixest_split_colon(treat))))
  fe_all <- unique(c(
    fe_m_cols,
    if (inherits(model.m, "fixest") && !is.null(model.m$fml_all$fixef)) all.vars(model.m$fml_all$fixef),
    if (inherits(model.y, "fixest") && !is.null(model.y$fml_all$fixef)) all.vars(model.y$fml_all$fixef)
  ))
  cand <- intersect(fe_all, setdiff(common_cols, exclude))
  # Keep discrete/factor/character/integer/Date/yearmon columns, or explicit FE vars
  cand <- cand[vapply(cand, function(v) {
    x <- m.data[[v]]
    (v %in% fe_m_cols) || is.factor(x) || is.character(x) || is.integer(x) ||
      inherits(x, c("Date", "POSIXt", "yearmon", "yearqtr")) ||
      (is.numeric(x) && all(is.na(x) | abs(x - round(x)) < 1e-8))
  }, logical(1))]

  if (length(cand) > 0L && length(cand) <= 12L) {
    max_k <- min(3L, length(cand))
    for (k in seq_len(max_k)) {
      combos <- utils::combn(cand, k, simplify = FALSE)
      uniq_combos <- combos[vapply(combos, function(s) {
        !anyDuplicated(fixest_multi_key(m.data, s))
      }, logical(1))]
      if (length(uniq_combos) == 0L) next
      # Prefer subsets where all y.data keys match m.data
      match_rates <- vapply(uniq_combos, function(s) {
        mean(fixest_multi_key(y.data, s) %in% fixest_multi_key(m.data, s))
      }, numeric(1))
      best_rate <- max(match_rates)
      if (best_rate > 0) {
        winners <- uniq_combos[match_rates >= best_rate - 1e-12]
        if (length(winners) == 1L) {
          return(list(key_cols = winners[[1L]], auto = TRUE))
        }
      }
    }
  }

  stop(
    "mediator and outcome models have different numbers of observations and unique group keys could not be unambiguously determined; pass key column names via group.out = c(...)",
    call. = FALSE
  )
}

fixest_resolve_group_map <- function(model.m, model.y, m.data, y.data,
                                     treat = NULL, mediator = NULL,
                                     group.out = NULL) {
  det <- fixest_detect_group_keys(model.m, model.y, m.data, y.data,
                                  treat = treat, mediator = mediator,
                                  group.out = group.out)
  if (det$auto) {
    message(sprintf(
      "Mapping group-level mediator (%d rows) to outcome (%d rows) by: %s",
      nrow(m.data), nrow(y.data), paste(det$key_cols, collapse = ", ")
    ))
  }
  k_m <- fixest_multi_key(m.data, det$key_cols)
  k_y <- fixest_multi_key(y.data, det$key_cols)
  map_m_to_y <- match(k_y, k_m)
  if (anyNA(map_m_to_y)) {
    stop(sprintf(
      "%d outcome observations have no matching (%s) group in mediator model; set dropobs = TRUE to restrict both models to common groups",
      sum(is.na(map_m_to_y)), paste(det$key_cols, collapse = ", ")
    ), call. = FALSE)
  }
  list(key_cols = det$key_cols, map_m_to_y = as.integer(map_m_to_y))
}

fixest_nonfixest_rows <- function(m_other, n_orig) {
  mf <- stats::model.frame(m_other)
  na_act <- attr(mf, "na.action")
  if (!is.null(na_act) && (nrow(mf) + length(na_act) == n_orig)) {
    return(setdiff(seq_len(n_orig), as.integer(na_act)))
  }
  if (nrow(mf) == n_orig) {
    return(seq_len(n_orig))
  }
  rn <- suppressWarnings(as.integer(row.names(mf)))
  if (!anyNA(rn) && all(rn >= 1L & rn <= n_orig)) {
    return(rn)
  }
  stop("could not align observations between fixest and non-fixest models for dropobs = TRUE",
       call. = FALSE)
}

fixest_refit_on_subset <- function(m, sub_data, keep_rows, n_orig) {
  cl <- m$call
  f1 <- fixest_single_formula(m)
  if (!is.null(f1)) {
    cl$fml <- f1
  }
  cl$data <- sub_data
  cl$subset <- NULL
  cl$notes <- FALSE
  cl$warn <- FALSE
  call_env <- if (is.environment(m$call_env)) m$call_env else parent.frame()

  if (!is.null(cl$weights) && !fixest_is_tilde_call(cl$weights)) {
    w_all <- tryCatch(
      eval(cl$weights, envir = call_env),
      error = function(e) NULL
    )
    if (!is.null(w_all) && length(w_all) == n_orig) {
      cl$weights <- w_all[keep_rows]
    }
  }
  if (!is.null(cl$offset) && !fixest_is_tilde_call(cl$offset)) {
    o_all <- tryCatch(
      eval(cl$offset, envir = call_env),
      error = function(e) NULL
    )
    if (!is.null(o_all) && length(o_all) == n_orig) {
      cl$offset <- o_all[keep_rows]
    }
  }
  eval(cl, envir = call_env)
}

fixest_refit_other_on_subset <- function(m_other, sub_data, keep_rows, n_orig, call_env) {
  cl <- stats::getCall(m_other)
  cl$data <- sub_data
  cl$subset <- NULL
  if (!is.null(cl$weights)) {
    w_sym <- cl$weights
    if (!(is.name(w_sym) && as.character(w_sym) %in% names(sub_data))) {
      w_all <- tryCatch(eval(w_sym, envir = call_env), error = function(e) NULL)
      if (!is.null(w_all) && length(w_all) == n_orig) {
        cl$weights <- w_all[keep_rows]
      }
    }
  }
  eval(cl, envir = call_env)
}

fixest_dropobs <- function(model.m, model.y, cluster = NULL,
                           treat = NULL, mediator = NULL, group.out = NULL,
                           call_env = parent.frame()) {
  is_fx_m <- inherits(model.m, "fixest")
  is_fx_y <- inherits(model.y, "fixest")

  orig_m <- if (is_fx_m) fixest_orig_data(model.m) else NULL
  orig_y <- if (is_fx_y) fixest_orig_data(model.y) else NULL

  # Group-level mediator (e.g. zone-month o0) paired with finer outcome (e.g. dyadic d0)
  if (is_fx_m && is_fx_y && nrow(orig_m) < nrow(orig_y)) {
    cur_m <- orig_m
    cur_y <- orig_y
    cum_rows_y <- seq_len(nrow(orig_y))

    for (pass in seq_len(5L)) {
      n_cm <- nrow(cur_m); n_cy <- nrow(cur_y)
      rows_m <- fixest_eval_sample(model.m, orig_data = cur_m)$eval_rows
      rows_y <- fixest_eval_sample(model.y, orig_data = cur_y)$eval_rows
      df_m_eval <- cur_m[rows_m, , drop = FALSE]
      df_y_eval <- cur_y[rows_y, , drop = FALSE]

      det <- fixest_detect_group_keys(model.m, model.y, df_m_eval, df_y_eval,
                                      treat = treat, mediator = mediator,
                                      group.out = group.out)
      k_m <- fixest_multi_key(df_m_eval, det$key_cols)
      k_y <- fixest_multi_key(df_y_eval, det$key_cols)
      common_k <- intersect(k_m, k_y)
      if (length(common_k) == 0L) {
        stop("no common groups remaining between mediator and outcome models",
             call. = FALSE)
      }
      if (fixest_has_panel_lag(model.y)) {
        if (all(k_y %in% k_m)) {
          break
        }
        k_y_all <- fixest_multi_key(cur_y, det$key_cols)
        keep_y <- which(k_y_all %in% k_m)
        if (length(keep_y) == 0L) {
          stop("no common groups remaining between mediator and outcome models",
               call. = FALSE)
        }
        sub_y <- cur_y[keep_y, , drop = FALSE]
        cum_rows_y <- cum_rows_y[keep_y]
        model.y <- fixest_refit_on_subset(model.y, sub_y, keep_y, n_cy)
        cur_y <- sub_y
        next
      }
      if (all(k_m %in% common_k) && all(k_y %in% common_k)) {
        break
      }

      keep_m <- rows_m[k_m %in% common_k]
      keep_y <- rows_y[k_y %in% common_k]
      sub_m <- cur_m[keep_m, , drop = FALSE]
      sub_y <- cur_y[keep_y, , drop = FALSE]
      cum_rows_y <- cum_rows_y[keep_y]

      model.m <- fixest_refit_on_subset(model.m, sub_m, keep_m, n_cm)
      model.y <- fixest_refit_on_subset(model.y, sub_y, keep_y, n_cy)
      cur_m <- sub_m
      cur_y <- sub_y
    }

    if (!is.null(cluster) && !inherits(cluster, "formula") && !is.character(cluster)) {
      if (NROW(cluster) == nrow(orig_y)) {
        cluster <- if (is.data.frame(cluster) || is.matrix(cluster)) {
          cluster[cum_rows_y, , drop = FALSE]
        } else {
          cluster[cum_rows_y]
        }
        if (is.factor(cluster)) cluster <- droplevels(cluster)
      }
    }
    return(list(model.m = model.m, model.y = model.y, cluster = cluster))
  }

  # Same-level alignment
  orig_data <- if (is_fx_y) orig_y else orig_m
  if (is_fx_m && is_fx_y) {
    if (nrow(orig_m) != nrow(orig_data)) {
      stop("cannot align dropobs across fixest models fitted on datasets of different row counts",
           call. = FALSE)
    }
    extra_cols <- setdiff(names(orig_m), names(orig_data))
    if (length(extra_cols) > 0L) {
      orig_data[extra_cols] <- orig_m[extra_cols]
    }
  }

  cur_data <- orig_data
  cum_rows <- seq_len(nrow(orig_data))

  for (pass in seq_len(5L)) {
    n_cur <- nrow(cur_data)
    rows_m <- if (is_fx_m) {
      fixest_eval_sample(model.m, orig_data = cur_data)$eval_rows
    } else {
      fixest_nonfixest_rows(model.m, n_cur)
    }
    rows_y <- if (is_fx_y) {
      fixest_eval_sample(model.y, orig_data = cur_data)$eval_rows
    } else {
      fixest_nonfixest_rows(model.y, n_cur)
    }

    if (identical(rows_m, rows_y)) {
      break
    }

    # If model.y uses panel lag/lead operators l()/f(), rows_y is naturally a subset
    # of rows_m (boundary/post-gap periods dropped by lag); do not drop those rows
    # from orig_data or refitting will erode subsequent periods.
    if (is_fx_y && fixest_has_panel_lag(model.y)) {
      if (all(rows_y %in% rows_m)) {
        break
      }
      if (is_fx_m && fixest_has_panel_lag(model.m)) {
        stop("cannot align dropobs = TRUE when both mediator and outcome fixest models use panel lag/lead operators l()/f() on differing samples",
             call. = FALSE)
      }
      common_rows <- rows_m
    } else {
      common_rows <- rows_y[rows_y %in% rows_m]
    }
    if (length(common_rows) == 0L) {
      stop("no common observations remaining between mediator and outcome models",
           call. = FALSE)
    }

    sub_data <- cur_data[common_rows, , drop = FALSE]
    cum_rows <- cum_rows[common_rows]

    model.m <- if (is_fx_m) {
      fixest_refit_on_subset(model.m, sub_data, common_rows, n_cur)
    } else {
      fixest_refit_other_on_subset(model.m, sub_data, common_rows, n_cur, call_env)
    }
    model.y <- if (is_fx_y) {
      fixest_refit_on_subset(model.y, sub_data, common_rows, n_cur)
    } else {
      fixest_refit_other_on_subset(model.y, sub_data, common_rows, n_cur, call_env)
    }
    cur_data <- sub_data
  }

  if (!is.null(cluster) && !inherits(cluster, "formula") && !is.character(cluster)) {
    n0 <- nrow(orig_data)
    if (NROW(cluster) == n0) {
      cluster <- if (is.data.frame(cluster) || is.matrix(cluster)) {
        cluster[cum_rows, , drop = FALSE]
      } else {
        cluster[cum_rows]
      }
      if (is.factor(cluster)) {
        cluster <- droplevels(cluster)
      }
    } else {
      warning("cluster IDs may not correctly match original observations due to missing data",
              call. = FALSE)
    }
  }

  list(model.m = model.m, model.y = model.y, cluster = cluster)
}

fixest_vcov_mat <- function(m, robustSE = FALSE, cluster = NULL, eval_rows = NULL) {
  cf_names <- names(stats::coef(m))
  if (robustSE) {
    V <- stats::vcov(m, vcov = "hetero")
  } else if (!is.null(cluster)) {
    if (inherits(cluster, "formula") || is.character(cluster)) {
      V <- stats::vcov(m, cluster = cluster)
    } else {
      n0 <- m$nobs_origin
      n_cl <- NROW(cluster)
      if (!is.null(n0) && n_cl == n0) {
        V <- stats::vcov(m, cluster = cluster)
      } else if (!is.null(n0) && !is.null(eval_rows) && n_cl == length(eval_rows)) {
        if (is.data.frame(cluster)) {
          cl_full <- as.data.frame(lapply(cluster, function(col) {
            out <- rep(NA, n0)
            if (is.factor(col)) {
              out <- factor(rep(NA_character_, n0), levels = levels(col))
            }
            out[eval_rows] <- col
            out
          }), stringsAsFactors = FALSE)
        } else {
          cl_full <- if (is.factor(cluster)) {
            factor(rep(NA_character_, n0), levels = levels(cluster))
          } else {
            rep(NA, n0)
          }
          cl_full[eval_rows] <- cluster
        }
        V <- stats::vcov(m, cluster = cl_full)
      } else {
        warning("length of cluster vector differs from original # of obs for fixest model",
                call. = FALSE)
        V <- stats::vcov(m, cluster = cluster)
      }
    }
  } else {
    V <- stats::vcov(m)
  }
  V <- as.matrix(V)
  V[cf_names, cf_names, drop = FALSE]
}

fixest_resolve_rem_part <- function(rp, newdata, raw) {
  if (rp %in% names(newdata)) {
    v <- newdata[[rp]]
    if (is.numeric(v)) return(v)
    if (is.logical(v)) return(as.numeric(v))
  }
  if (rp %in% colnames(raw)) {
    return(raw[, rp])
  }
  if (grepl("TRUE$", rp)) {
    base_v <- sub("TRUE$", "", rp)
    if (base_v %in% names(newdata) && is.logical(newdata[[base_v]])) {
      return(as.numeric(newdata[[base_v]]))
    }
  }
  if (grepl("::", rp, fixed = TRUE)) {
    var_nm <- sub("::.*$", "", rp)
    lvl_nm <- sub("^.*?::", "", rp)
    if (var_nm %in% names(newdata)) {
      return(as.numeric(as.character(newdata[[var_nm]]) == lvl_nm))
    }
  }
  if (grepl("^factor\\([^)]+\\).+$", rp)) {
    var_nm <- trimws(sub("^factor\\(([^)]+)\\).*$", "\\1", rp))
    lvl_nm <- sub("^factor\\([^)]+\\)", "", rp)
    if (var_nm %in% names(newdata)) {
      return(as.numeric(as.character(newdata[[var_nm]]) == lvl_nm))
    }
  }
  mm_rp <- stats::model.matrix(stats::as.formula(paste("~ 0 +", rp)), data = newdata)
  as.numeric(mm_rp[, 1L])
}

fixest_rhs_matrix <- function(m, newdata, treat_spec = NULL, treat_val = NULL) {
  cf_names <- names(stats::coef(m))
  raw <- stats::model.matrix(m, data = newdata, type = "rhs", collin.rm = FALSE)
  out <- matrix(0, nrow = nrow(newdata), ncol = length(cf_names),
                dimnames = list(NULL, cf_names))
  keep <- intersect(cf_names, colnames(raw))
  if (length(keep) > 0L) {
    out[, keep] <- raw[, match(keep, colnames(raw)), drop = FALSE]
  }

  if (!is.null(treat_spec) && isTRUE(treat_spec$is_interaction) && !is.null(treat_val)) {
    t_parts <- treat_spec$parts
    for (cn in cf_names) {
      cn_parts <- fixest_split_colon(cn)
      if (setequal(cn_parts, t_parts)) {
        out[, cn] <- treat_val
      } else if (all(t_parts %in% cn_parts) && length(cn_parts) > length(t_parts)) {
        rem_parts <- setdiff(cn_parts, t_parts)
        rem_vecs <- lapply(rem_parts, fixest_resolve_rem_part, newdata = newdata, raw = raw)
        out[, cn] <- treat_val * Reduce("*", rem_vecs)
      }
    }
  }
  out
}

fixest_active_base <- function(m, newdata_act, treat, mediator = NULL, covariates = NULL) {
  fe <- if (!is.null(m$sumFE)) as.numeric(m$sumFE) else rep(0, nrow(newdata_act))
  if (is.null(m$offset)) {
    return(fe)
  }
  off_expr <- m$call$offset
  cf_vars <- unique(c(treat, mediator, names(covariates)))
  if (fixest_is_tilde_call(off_expr) && any(all.vars(off_expr) %in% cf_vars)) {
    call_env <- if (is.environment(m$call_env)) m$call_env else baseenv()
    off <- as.numeric(eval(off_expr[[length(off_expr)]], envir = newdata_act, enclos = call_env))
  } else {
    off <- as.numeric(m$offset)
  }
  fe + off
}

# Collect maximal sub-expressions of `expr` containing `mediator` under +, -, (, :, *.
# Returns NULL if any product multiplies two mediator-containing factors (degree > 1).
fixest_collect_med_atoms <- function(expr, mediator) {
  if (is.name(expr)) {
    return(if (identical(as.character(expr), mediator)) list(expr) else list())
  }
  if (!is.call(expr)) {
    return(list())
  }
  op <- as.character(expr[[1L]])
  if (op %in% c("+", "-", "(")) {
    parts <- lapply(as.list(expr)[-1L], fixest_collect_med_atoms, mediator = mediator)
    if (any(vapply(parts, is.null, logical(1)))) return(NULL)
    return(unlist(parts, recursive = FALSE))
  }
  if (op %in% c(":", "*")) {
    parts <- lapply(as.list(expr)[-1L], fixest_collect_med_atoms, mediator = mediator)
    if (any(vapply(parts, is.null, logical(1)))) return(NULL)
    has_m <- vapply(parts, function(p) length(p) > 0L, logical(1))
    if (sum(has_m) > 1L) return(NULL)
    return(unlist(parts, recursive = FALSE))
  }
  if (mediator %in% all.vars(expr)) {
    return(list(expr))
  }
  list()
}

fixest_is_pointwise_math <- function(expr, mediator) {
  if (is.name(expr) || !is.call(expr)) {
    return(TRUE)
  }
  allowed <- c("+", "-", "*", "/", "^", "(", "I",
               "log", "log1p", "log2", "log10",
               "sqrt", "exp", "expm1", "abs", "pmax", "pmin")
  op <- as.character(expr[[1L]])
  if (!(op %in% allowed)) {
    return(FALSE)
  }
  all(vapply(as.list(expr)[-1L], fixest_is_pointwise_math, logical(1), mediator = mediator))
}

# Compile a fast, numerically certified linear-in-transformed-mediator representation:
#   X_Y(t, M) = A(t) + z(M) * D(t)
# Handles linear M, pointwise nonlinear transforms (log(M+1), log1p(M), sqrt(M), I(M^2)),
# and dynamic panel lags/leads (l(M, k), l(log(M+1), k), f(M, k)), with or without
# interactions with treatment or moderators.
fixest_compile_mediator_basis <- function(model.y, y_act_t1, y_act_t0,
                                          panel_t1, panel_t0, act_orig,
                                          samp.y, samp.m, grp_map, m.data,
                                          mediator, isFactorM,
                                          treat_spec.y, cat.1, cat.0) {
  n_act <- nrow(y_act_t1)
  if (isFactorM || !is.numeric(y_act_t1[[mediator]]) || n_act == 0L) {
    return(NULL)
  }

  atoms <- fixest_collect_med_atoms(model.y$fml_all$linear[[3L]], mediator)
  if (is.null(atoms)) {
    return(NULL)
  }
  atom_keys <- vapply(atoms, function(a) paste(deparse(a), collapse = ""), character(1))
  uniq_idx <- !duplicated(atom_keys)
  uniq_atoms <- atoms[uniq_idx]

  # Case 0: outcome model has no mediator term at all (ADE only, ACME = 0)
  if (length(uniq_atoms) == 0L) {
    if (!is.null(panel_t1)) {
      A1 <- fixest_rhs_matrix(model.y, panel_t1, treat_spec = treat_spec.y, treat_val = cat.1)[act_orig, , drop = FALSE]
      A0 <- fixest_rhs_matrix(model.y, panel_t0, treat_spec = treat_spec.y, treat_val = cat.0)[act_orig, , drop = FALSE]
    } else {
      A1 <- fixest_rhs_matrix(model.y, y_act_t1, treat_spec = treat_spec.y, treat_val = cat.1)
      A0 <- fixest_rhs_matrix(model.y, y_act_t0, treat_spec = treat_spec.y, treat_val = cat.0)
    }
    Z0 <- matrix(0, nrow = nrow(A1), ncol = ncol(A1), dimnames = dimnames(A1))
    return(list(A1 = A1, D1 = Z0, A0 = A0, D0 = Z0,
                m_src_act = rep(1L, n_act),
                eval_inner = function(v) rep(0, length(v))))
  }

  if (length(uniq_atoms) != 1L) {
    return(NULL)
  }

  atom <- uniq_atoms[[1L]]
  is_lag <- is.call(atom) && (as.character(atom[[1L]]) %in% c("l", "f"))
  call_env <- if (is.environment(model.y$call_env)) model.y$call_env else baseenv()

  if (is_lag) {
    if (is.null(panel_t1)) {
      return(NULL)
    }
    op <- as.character(atom[[1L]])
    inner <- atom[[2L]]
    k_raw <- if (length(atom) >= 3L) {
      tryCatch(eval(atom[[3L]], envir = call_env), error = function(e) NULL)
    } else {
      1L
    }
    if (!is.numeric(k_raw) || length(k_raw) != 1L || is.na(k_raw)) {
      return(NULL)
    }
    k_lag <- if (identical(op, "f")) -as.integer(k_raw) else as.integer(k_raw)
    if (!fixest_is_pointwise_math(inner, mediator) || !setequal(all.vars(inner), mediator)) {
      return(NULL)
    }
    src_all <- fixest_lag_source_rows(model.y, panel_t1, k_lag)
    src_orig_act <- src_all[act_orig]
    if (anyNA(src_orig_act)) {
      return(NULL)
    }
    if (!is.null(grp_map)) {
      k_src <- fixest_multi_key(panel_t1[src_orig_act, , drop = FALSE], grp_map$key_cols)
      m_src_act <- match(k_src, fixest_multi_key(m.data, grp_map$key_cols))
    } else if (!is.null(samp.m)) {
      m_src_act <- match(src_orig_act, samp.m$eval_rows)
    } else {
      m_src_act <- src_orig_act
    }
    if (anyNA(m_src_act)) {
      stop("some lagged mediator observations required by outcome model are missing from the mediator model sample",
           call. = FALSE)
    }
  } else {
    inner <- atom
    if (!fixest_is_pointwise_math(inner, mediator) || !setequal(all.vars(inner), mediator)) {
      return(NULL)
    }
    src_orig_act <- act_orig
    if (!is.null(grp_map)) {
      m_src_act <- grp_map$map_m_to_y[samp.y$active_pos]
    } else if (!is.null(samp.m)) {
      m_src_act <- match(act_orig, samp.m$eval_rows)
    } else {
      m_src_act <- samp.y$active_pos
    }
    if (anyNA(m_src_act)) {
      return(NULL)
    }
  }

  eval_inner <- function(m_sub) {
    env <- list()
    env[[mediator]] <- m_sub
    as.numeric(eval(inner, envir = env, enclos = baseenv()))
  }

  # Choose two scalar probe points where eval_inner is finite and distinct
  probe_pairs <- list(c(0, 1), c(1, 2), c(2, 5))
  chosen_pair <- NULL
  for (pp in probe_pairs) {
    z_pair <- tryCatch(suppressWarnings(eval_inner(pp)), error = function(e) c(NA_real_, NA_real_))
    if (all(is.finite(z_pair)) && abs(z_pair[2L] - z_pair[1L]) > 1e-12) {
      chosen_pair <- pp
      z_a_val <- z_pair[1L]
      z_b_val <- z_pair[2L]
      break
    }
  }
  if (is.null(chosen_pair)) {
    return(NULL)
  }

  use_panel <- is_lag || !is.null(panel_t1)
  mm_eval <- function(base_df, m_vec, treat_val) {
    tmp <- base_df
    tmp[[mediator]] <- m_vec
    X <- fixest_rhs_matrix(model.y, tmp, treat_spec = treat_spec.y, treat_val = treat_val)
    if (use_panel) X[act_orig, , drop = FALSE] else X
  }

  base1 <- if (use_panel) panel_t1 else y_act_t1
  base0 <- if (use_panel) panel_t0 else y_act_t0
  n_base <- nrow(base1)
  dz <- z_b_val - z_a_val

  Xa1 <- mm_eval(base1, rep(chosen_pair[1L], n_base), cat.1)
  Xb1 <- mm_eval(base1, rep(chosen_pair[2L], n_base), cat.1)
  D1 <- (Xb1 - Xa1) / dz
  A1 <- Xa1 - z_a_val * D1

  Xa0 <- mm_eval(base0, rep(chosen_pair[1L], n_base), cat.0)
  Xb0 <- mm_eval(base0, rep(chosen_pair[2L], n_base), cat.0)
  D0 <- (Xb0 - Xa0) / dz
  A0 <- Xa0 - z_a_val * D0

  # Deterministic certificate check on a varying input (does not touch RNG)
  if (use_panel) {
    Mc <- chosen_pair[2L] + (seq_len(n_base) %% 17L) * 0.43
    Xc1 <- mm_eval(base1, Mc, cat.1)
    zc <- eval_inner(Mc[src_orig_act])
    err <- max(abs(Xc1 - (A1 + sweep(D1, 1L, zc, "*"))))
  } else {
    n_chk <- min(n_act, 50L)
    chk_idx <- seq_len(n_chk)
    Mc <- chosen_pair[2L] + (chk_idx %% 17L) * 0.43
    tmp <- y_act_t1[chk_idx, , drop = FALSE]
    tmp[[mediator]] <- Mc
    Xc1 <- fixest_rhs_matrix(model.y, tmp, treat_spec = treat_spec.y, treat_val = cat.1)
    zc <- eval_inner(Mc)
    err <- max(abs(Xc1 - (A1[chk_idx, , drop = FALSE] + sweep(D1[chk_idx, , drop = FALSE], 1L, zc, "*"))))
  }

  if (!is.finite(err) || err >= 1e-10) {
    return(NULL)
  }

  list(
    A1 = A1, D1 = D1,
    A0 = A0, D0 = D0,
    m_src_act = as.integer(m_src_act),
    eval_inner = eval_inner
  )
}

fixest_fe_proj_rhs <- function(m) {
  cf <- stats::coef(m)
  if (length(cf) == 0L || is.null(m[["fixef_id"]]) || length(m[["fixef_id"]]) == 0L) {
    return(NULL)
  }
  cf_names <- names(cf)
  raw <- stats::model.matrix(m, type = "rhs", collin.rm = FALSE)
  X_obs <- matrix(0, nrow = stats::nobs(m), ncol = length(cf_names),
                  dimnames = list(NULL, cf_names))
  keep <- intersect(cf_names, colnames(raw))
  if (length(keep) > 0L) {
    X_obs[, keep] <- raw[, match(keep, colnames(raw)), drop = FALSE]
  }
  fe_reord <- m[["fe.reorder"]]
  f_list <- if (!is.null(fe_reord)) m[["fixef_id"]][fe_reord] else m[["fixef_id"]]
  sv_list <- m[["slope_variables_reordered"]]
  sf_vec <- if (!is.null(sv_list)) {
    if (!is.null(m[["slope_flag_reordered"]])) m[["slope_flag_reordered"]] else m[["slope_flag"]]
  } else {
    NULL
  }
  w_fe <- if (is_fixest_fepois(m)) m[["irls_weights"]] else m[["weights"]]
  iter_fe <- if (!is.null(m[["fixef.iter"]])) max(2000L, as.integer(m[["fixef.iter"]])) else 10000L
  tol_fe <- if (!is.null(m[["fixef.tol"]])) min(1e-6, as.numeric(m[["fixef.tol"]])) else 1e-8

  if (is.null(w_fe)) {
    dm <- fixest::demean(
      X = X_obs,
      f = f_list,
      slope.vars = sv_list,
      slope.flag = sf_vec,
      fixef.reorder = FALSE,
      iter = iter_fe,
      tol = tol_fe,
      notes = FALSE,
      as.matrix = TRUE
    )
  } else {
    dm <- fixest::demean(
      X = X_obs,
      f = f_list,
      slope.vars = sv_list,
      slope.flag = sf_vec,
      fixef.reorder = FALSE,
      weights = w_fe,
      iter = iter_fe,
      tol = tol_fe,
      notes = FALSE,
      as.matrix = TRUE
    )
  }
  X_tilde <- matrix(as.numeric(dm), nrow = nrow(X_obs), ncol = ncol(X_obs),
                    dimnames = dimnames(X_obs))
  P_X <- X_obs - X_tilde
  list(P_X = P_X, shift_hat = as.numeric(P_X %*% cf))
}

fixest_prep_mediator <- function(model.m, pred.data.t, pred.data.c, samp.m,
                                 treat, covariates,
                                 treat_spec = NULL, cat.1 = NULL, cat.0 = NULL,
                                 panel.m = NULL, m.data = NULL,
                                 isFactorT = FALSE, t.levels = NULL) {
  act <- samp.m$active_pos
  act_orig <- as.integer(fixest::obs(model.m))
  n <- nrow(pred.data.t)
  is_feols <- is_fixest_feols(model.m)
  if (length(act) > 0L) {
    dt_act <- pred.data.t[act, , drop = FALSE]
    dc_act <- pred.data.c[act, , drop = FALSE]
    if (!is.null(panel.m)) {
      ref_m <- if (!is.null(m.data)) m.data else pred.data.t
      p_base <- fixest_set_covariates(panel.m, ref_m, covariates)
      p_t <- fixest_set_treat(p_base, treat, cat.1, isFactorT, t.levels, treat_spec = treat_spec)
      p_c <- fixest_set_treat(p_base, treat, cat.0, isFactorT, t.levels, treat_spec = treat_spec)
      X_t <- fixest_rhs_matrix(model.m, p_t, treat_spec = treat_spec, treat_val = cat.1)[act_orig, , drop = FALSE]
      X_c <- fixest_rhs_matrix(model.m, p_c, treat_spec = treat_spec, treat_val = cat.0)[act_orig, , drop = FALSE]
    } else {
      X_t <- fixest_rhs_matrix(model.m, dt_act, treat_spec = treat_spec, treat_val = cat.1)
      X_c <- fixest_rhs_matrix(model.m, dc_act, treat_spec = treat_spec, treat_val = cat.0)
    }
    base_t <- fixest_active_base(model.m, dt_act, treat = treat, covariates = covariates)
    base_c <- fixest_active_base(model.m, dc_act, treat = treat, covariates = covariates)
    fe_proj <- fixest_fe_proj_rhs(model.m)
    if (!is.null(fe_proj)) {
      X_t <- X_t - fe_proj$P_X
      X_c <- X_c - fe_proj$P_X
      base_t <- base_t + fe_proj$shift_hat
      base_c <- base_c + fe_proj$shift_hat
    }
  } else {
    X_t <- X_c <- NULL
    base_t <- base_c <- numeric(0)
  }
  warn_env <- new.env(parent = emptyenv())
  warn_env$warned <- FALSE
  list(
    n = n,
    act = act,
    is_feols = is_feols,
    sigma = if (is_feols) stats::sigma(model.m) else NULL,
    X_t = X_t,
    X_c = X_c,
    base_t = base_t,
    base_c = base_c,
    warn_env = warn_env
  )
}

fixest_draw_mediator_batch <- function(prep_m, MModel_sub) {
  b <- nrow(MModel_sub)
  n <- prep_m$n
  act <- prep_m$act
  n_act <- length(act)

  if (prep_m$is_feols) {
    mu1 <- sweep(tcrossprod(MModel_sub, prep_m$X_t), 2L, prep_m$base_t, "+")
    mu0 <- sweep(tcrossprod(MModel_sub, prep_m$X_c), 2L, prep_m$base_c, "+")
    err <- matrix(stats::rnorm(b * n, mean = 0, sd = prep_m$sigma), nrow = b)
    return(list(M1 = mu1 + err, M0 = mu0 + err))
  }

  M1 <- matrix(0, nrow = b, ncol = n)
  M0 <- matrix(0, nrow = b, ncol = n)
  if (n_act > 0L) {
    eta1 <- sweep(tcrossprod(MModel_sub, prep_m$X_t), 2L, prep_m$base_t, "+")
    eta0 <- sweep(tcrossprod(MModel_sub, prep_m$X_c), 2L, prep_m$base_c, "+")
    max_eta <- suppressWarnings(max(eta1, eta0, na.rm = TRUE))
    if (is.finite(max_eta) && max_eta > 80 && !is.null(prep_m$warn_env) &&
        !isTRUE(prep_m$warn_env$warned)) {
      prep_m$warn_env$warned <- TRUE
      warning(
        "extreme linear predictor values (> 80 on log scale) encountered in fepois mediator simulation; check that control.value and treat.value lie within the in-sample support of 'treat'",
        call. = FALSE
      )
    }
    eta1 <- pmin(eta1, 300)
    eta0 <- pmin(eta0, 300)
    M1[, act] <- matrix(stats::rpois(b * n_act, lambda = exp(eta1)), nrow = b)
    M0[, act] <- matrix(stats::rpois(b * n_act, lambda = exp(eta0)), nrow = b)
  }
  list(M1 = M1, M0 = M0)
}

fixest_set_covariates <- function(df, ref_df, covariates) {
  if (is.null(covariates)) {
    return(df)
  }
  for (p in seq_along(covariates)) {
    vl <- names(covariates)[p]
    if (vl %in% names(df)) {
      if (is.factor(df[, vl])) {
        df[, vl] <- factor(covariates[[p]], levels = levels(ref_df[, vl]))
      } else {
        df[, vl] <- covariates[[p]]
      }
    }
  }
  df
}

fixest_set_treat <- function(df, treat, val, isFactorT, t.levels,
                             control = NULL, ctrl_val = NULL,
                             treat_spec = NULL) {
  if (!is.null(treat_spec) && isTRUE(treat_spec$is_interaction)) {
    return(df)
  }
  if (isFactorT) {
    df[, treat] <- factor(val, levels = t.levels)
    if (!is.null(control)) {
      df[, control] <- factor(ctrl_val, levels = t.levels)
    }
  } else {
    df[, treat] <- val
    if (!is.null(control)) {
      df[, control] <- ctrl_val
    }
  }
  df
}

fixest_sim_outcome_effects <- function(model.y, YModel, y.data, samp.y,
                                       weights, treat, mediator, covariates,
                                       control, isFactorT, t.levels, cat.0, cat.1,
                                       isFactorM, m.levels, m,
                                       isOrdered.m = FALSE,
                                       treat_spec.y = NULL,
                                       map_m_to_y = NULL,
                                       panel.y = NULL,
                                       samp.m = NULL,
                                       grp_map = NULL,
                                       m.data = NULL,
                                       PredictM1 = NULL, PredictM0 = NULL,
                                       prep_m = NULL, MModel = NULL,
                                       return_full_array = FALSE) {
  sims <- nrow(YModel)
  n <- nrow(y.data)
  act <- samp.y$active_pos
  act_orig <- as.integer(fixest::obs(model.y))
  n_act <- length(act)
  is_fepois_y <- is_fixest_fepois(model.y)
  w_act <- if (n_act > 0L) weights[act] / sum(weights) else numeric(0)

  if (n_act == 0L) {
    if (return_full_array) {
      return(array(0, dim = c(n, sims, 4L)))
    }
    z <- matrix(0, nrow = 1L, ncol = sims)
    return(list(delta.1 = z, delta.0 = z, zeta.1 = z, zeta.0 = z))
  }

  y_act <- y.data[act, , drop = FALSE]
  y_act <- fixest_set_covariates(y_act, y.data, covariates)
  y_act_t1 <- fixest_set_treat(y_act, treat, cat.1, isFactorT, t.levels,
                               control, cat.0, treat_spec = treat_spec.y)
  y_act_t0 <- fixest_set_treat(y_act, treat, cat.0, isFactorT, t.levels,
                               control, cat.1, treat_spec = treat_spec.y)

  panel_t1 <- panel_t0 <- NULL
  if (!is.null(panel.y)) {
    p_base <- fixest_set_covariates(panel.y, y.data, covariates)
    panel_t1 <- fixest_set_treat(p_base, treat, cat.1, isFactorT, t.levels,
                                 control, cat.0, treat_spec = treat_spec.y)
    panel_t0 <- fixest_set_treat(p_base, treat, cat.0, isFactorT, t.levels,
                                 control, cat.1, treat_spec = treat_spec.y)
  }

  base_t1 <- fixest_active_base(model.y, y_act_t1, treat = treat,
                                mediator = mediator, covariates = covariates)
  base_t0 <- fixest_active_base(model.y, y_act_t0, treat = treat,
                                mediator = mediator, covariates = covariates)

  basis <- fixest_compile_mediator_basis(
    model.y = model.y, y_act_t1 = y_act_t1, y_act_t0 = y_act_t0,
    panel_t1 = panel_t1, panel_t0 = panel_t0, act_orig = act_orig,
    samp.y = samp.y, samp.m = samp.m, grp_map = grp_map, m.data = m.data,
    mediator = mediator, isFactorM = isFactorM,
    treat_spec.y = treat_spec.y, cat.1 = cat.1, cat.0 = cat.0
  )

  fe_proj_y <- fixest_fe_proj_rhs(model.y)
  if (!is.null(fe_proj_y)) {
    base_t1 <- base_t1 + fe_proj_y$shift_hat
    base_t0 <- base_t0 + fe_proj_y$shift_hat
    if (!is.null(basis)) {
      basis$A1 <- basis$A1 - fe_proj_y$P_X
      basis$A0 <- basis$A0 - fe_proj_y$P_X
    }
  }

  # Precompute mapping for fallback path if basis is NULL
  if (is.null(basis)) {
    if (!is.null(panel_t1)) {
      if (!is.null(grp_map)) {
        k_pan <- fixest_multi_key(panel_t1, grp_map$key_cols)
        k_m <- fixest_multi_key(m.data, grp_map$key_cols)
        pan_m_map <- match(k_pan, k_m)
        pan_fill_rows <- which(!is.na(pan_m_map))
        pan_fill_src <- pan_m_map[pan_fill_rows]
      } else if (!is.null(samp.m)) {
        pan_fill_rows <- samp.m$eval_rows
        pan_fill_src <- seq_along(samp.m$eval_rows)
      } else {
        pan_fill_rows <- seq_len(nrow(panel_t1))
        pan_fill_src <- seq_len(nrow(panel_t1))
      }
    } else {
      m_idx_act <- if (!is.null(map_m_to_y)) map_m_to_y[act] else if (!is.null(samp.m)) match(act_orig, samp.m$eval_rows) else act
    }
  }

  if (return_full_array) {
    effects.tmp <- array(0, dim = c(n, sims, 4L))
  } else {
    delta.1 <- delta.0 <- zeta.1 <- zeta.0 <- matrix(NA_real_, nrow = 1L, ncol = sims)
  }

  n_med <- if (!is.null(prep_m)) prep_m$n else ncol(PredictM1)
  batch_size <- max(1L, min(sims, as.integer(floor(2e6 / max(1L, max(n_act, n_med))))))
  starts <- seq.int(1L, sims, by = batch_size)
  warned_y <- FALSE

  for (b_start in starts) {
    b_end <- min(sims, b_start + batch_size - 1L)
    idx_b <- b_start:b_end

    if (!is.null(prep_m)) {
      mb <- fixest_draw_mediator_batch(prep_m, MModel[idx_b, , drop = FALSE])
      M1_full <- mb$M1
      M0_full <- mb$M0
    } else {
      M1_full <- PredictM1[idx_b, , drop = FALSE]
      M0_full <- PredictM0[idx_b, , drop = FALSE]
    }

    for (k in seq_along(idx_b)) {
      j <- idx_b[k]
      beta_j <- as.numeric(YModel[j, ])

      if (!is.null(basis)) {
        z1_j <- basis$eval_inner(M1_full[k, basis$m_src_act])
        z0_j <- basis$eval_inner(M0_full[k, basis$m_src_act])

        a1_b <- as.numeric(basis$A1 %*% beta_j) + base_t1
        d1_b <- as.numeric(basis$D1 %*% beta_j)
        a0_b <- as.numeric(basis$A0 %*% beta_j) + base_t0
        d0_b <- as.numeric(basis$D0 %*% beta_j)

        eta11 <- a1_b + z1_j * d1_b
        eta10 <- a1_b + z0_j * d1_b
        eta01 <- a0_b + z1_j * d0_b
        eta00 <- a0_b + z0_j * d0_b
      } else if (!is.null(panel_t1)) {
        fe_adj <- if (!is.null(fe_proj_y)) as.numeric(fe_proj_y$P_X %*% beta_j) else 0
        set_panel_m <- function(df, m_row) {
          df[[mediator]] <- NA_real_
          df[[mediator]][pan_fill_rows] <- m_row[pan_fill_src]
          df
        }
        eta11 <- as.numeric(fixest_rhs_matrix(model.y, set_panel_m(panel_t1, M1_full[k, ]),
                                              treat_spec = treat_spec.y, treat_val = cat.1)[act_orig, , drop = FALSE] %*% beta_j) + base_t1 - fe_adj
        eta10 <- as.numeric(fixest_rhs_matrix(model.y, set_panel_m(panel_t1, M0_full[k, ]),
                                              treat_spec = treat_spec.y, treat_val = cat.1)[act_orig, , drop = FALSE] %*% beta_j) + base_t1 - fe_adj
        eta01 <- as.numeric(fixest_rhs_matrix(model.y, set_panel_m(panel_t0, M1_full[k, ]),
                                              treat_spec = treat_spec.y, treat_val = cat.0)[act_orig, , drop = FALSE] %*% beta_j) + base_t0 - fe_adj
        eta00 <- as.numeric(fixest_rhs_matrix(model.y, set_panel_m(panel_t0, M0_full[k, ]),
                                              treat_spec = treat_spec.y, treat_val = cat.0)[act_orig, , drop = FALSE] %*% beta_j) + base_t0 - fe_adj
      } else {
        fe_adj <- if (!is.null(fe_proj_y)) as.numeric(fe_proj_y$P_X %*% beta_j) else 0
        m1_j <- M1_full[k, m_idx_act]
        m0_j <- M0_full[k, m_idx_act]
        set_m <- function(df, mval) {
          if (isFactorM) {
            lvls <- if (isOrdered.m) 1:m else 0:(m - 1L)
            df[, mediator] <- factor(mval, levels = lvls, labels = m.levels)
          } else {
            df[, mediator] <- mval
          }
          df
        }
        eta11 <- as.numeric(fixest_rhs_matrix(model.y, set_m(y_act_t1, m1_j),
                                              treat_spec = treat_spec.y, treat_val = cat.1) %*% beta_j) + base_t1 - fe_adj
        eta10 <- as.numeric(fixest_rhs_matrix(model.y, set_m(y_act_t1, m0_j),
                                              treat_spec = treat_spec.y, treat_val = cat.1) %*% beta_j) + base_t1 - fe_adj
        eta01 <- as.numeric(fixest_rhs_matrix(model.y, set_m(y_act_t0, m1_j),
                                              treat_spec = treat_spec.y, treat_val = cat.0) %*% beta_j) + base_t0 - fe_adj
        eta00 <- as.numeric(fixest_rhs_matrix(model.y, set_m(y_act_t0, m0_j),
                                              treat_spec = treat_spec.y, treat_val = cat.0) %*% beta_j) + base_t0 - fe_adj
      }

      if (is_fepois_y) {
        max_eta_y <- suppressWarnings(max(eta11, eta10, eta01, eta00, na.rm = TRUE))
        if (is.finite(max_eta_y) && max_eta_y > 80 && !warned_y) {
          warned_y <- TRUE
          warning(
            "extreme linear predictor values (> 80 on log scale) encountered in fepois outcome simulation; check that control.value and treat.value lie within the in-sample support of 'treat'",
            call. = FALSE
          )
        }
        eta11 <- pmin(eta11, 300); eta10 <- pmin(eta10, 300)
        eta01 <- pmin(eta01, 300); eta00 <- pmin(eta00, 300)
        Y11 <- exp(eta11); Y10 <- exp(eta10)
        Y01 <- exp(eta01); Y00 <- exp(eta00)
      } else {
        Y11 <- eta11; Y10 <- eta10
        Y01 <- eta01; Y00 <- eta00
      }

      if (return_full_array) {
        effects.tmp[act, j, 1L] <- Y11 - Y10
        effects.tmp[act, j, 2L] <- Y01 - Y00
        effects.tmp[act, j, 3L] <- Y11 - Y01
        effects.tmp[act, j, 4L] <- Y10 - Y00
      } else {
        delta.1[1L, j] <- sum(w_act * (Y11 - Y10))
        delta.0[1L, j] <- sum(w_act * (Y01 - Y00))
        zeta.1[1L, j]  <- sum(w_act * (Y11 - Y01))
        zeta.0[1L, j]  <- sum(w_act * (Y10 - Y00))
      }
    }
  }

  if (return_full_array) {
    return(effects.tmp)
  }
  list(delta.1 = delta.1, delta.0 = delta.0, zeta.1 = zeta.1, zeta.0 = zeta.0)
}

fixest_refit_boot <- function(m, data_eval, index) {
  sub_d <- data_eval[index, , drop = FALSE]
  cl <- m$call
  f1 <- fixest_single_formula(m)
  if (!is.null(f1)) {
    cl$fml <- f1
  }
  cl$data <- sub_d
  cl$subset <- NULL
  cl$fixef.keep_names <- TRUE
  cl$notes <- FALSE
  cl$warn <- FALSE
  cl$cluster <- NULL
  cl$se <- NULL
  cl$vcov <- "iid"
  cl$weights <- if ("(weights)" %in% names(sub_d)) sub_d[["(weights)"]] else NULL
  if (!is.null(m$offset) && ".fixest_offset" %in% names(sub_d) &&
      !fixest_is_tilde_call(m$call$offset)) {
    cl$offset <- sub_d[[".fixest_offset"]]
  }
  call_env <- if (is.environment(m$call_env)) m$call_env else parent.frame()
  eval(cl, envir = call_env)
}

fixest_fe_key <- function(df, fv) {
  vars <- trimws(gsub("`", "", strsplit(fv, "^", fixed = TRUE)[[1L]]))
  if (length(vars) == 1L) {
    as.character(df[[vars]])
  } else {
    do.call(paste, c(lapply(vars, function(v) as.character(df[[v]])), list(sep = "\r")))
  }
}

fixest_predict_boot <- function(fit, train_df, newdata, mediator_col = NULL,
                                treat_spec = NULL, treat_val = NULL) {
  if (!is.null(treat_spec) && isTRUE(treat_spec$is_interaction) && !is.null(treat_val)) {
    lin <- as.numeric(fixest_rhs_matrix(fit, newdata, treat_spec = treat_spec,
                                        treat_val = treat_val) %*% stats::coef(fit))
    fe <- if (is.null(fit$fixef_vars)) {
      rep(0, nrow(newdata))
    } else {
      fe_obj <- suppressWarnings(stats::predict(fit, newdata = newdata, fixef = TRUE))
      if (is.data.frame(fe_obj) || is.matrix(fe_obj)) rowSums(fe_obj) else as.numeric(fe_obj)
    }
    off <- if (is.null(fit$offset)) {
      0
    } else if (fixest_is_tilde_call(fit$call$offset)) {
      call_env <- if (is.environment(fit$call_env)) fit$call_env else baseenv()
      as.numeric(eval(fit$call$offset[[length(fit$call$offset)]],
                      envir = newdata, enclos = call_env))
    } else if (".fixest_offset" %in% names(newdata)) {
      as.numeric(newdata[[".fixest_offset"]])
    } else {
      0
    }
    eta <- lin + fe + off
    p <- if (is_fixest_fepois(fit)) exp(eta) else eta
  } else {
    p <- as.numeric(suppressWarnings(stats::predict(fit, newdata = newdata, type = "response")))
  }

  if (is_fixest_fepois(fit) && anyNA(p) && !is.null(fit$fixef_removed)) {
    pre_idx <- fixest_eval_sample(fit, orig_data = train_df)$eval_rows
    valid_df <- train_df[pre_idx, , drop = FALSE]
    in_valid <- rep(TRUE, nrow(newdata))
    if (!is.null(mediator_col) && mediator_col %in% names(newdata)) {
      in_valid <- in_valid & !is.na(newdata[[mediator_col]])
    }
    for (fv in fit$fixef_vars) {
      k_train <- unique(fixest_fe_key(valid_df, fv))
      k_new <- fixest_fe_key(newdata, fv)
      in_valid <- in_valid & (k_new %in% k_train)
    }
    p[is.na(p) & in_valid] <- 0
  }
  p
}

fixest_boot_group_stat <- function(m.data, index, y.data, y_rows_by_grp, map_m_to_y,
                                   model.m, model.y, isFeols.m, isFepois.m,
                                   isFixest.m, isFixest.y, isGlm.m, isLm.m,
                                   FamilyM, weights, treat, mediator, covariates,
                                   control, isFactorT, t.levels, cat.0, cat.1,
                                   isFactorM, m.levels, m,
                                   treat_spec.m, treat_spec.y) {
  n_m <- nrow(m.data)
  n_y <- nrow(y.data)
  y_index <- unlist(y_rows_by_grp[index], use.names = FALSE)

  new.fit.M <- if (isFixest.m) {
    fixest_refit_boot(model.m, m.data, index)
  } else {
    cl_m <- stats::getCall(model.m)
    cl_m$data <- m.data[index, , drop = FALSE]
    if ("(weights)" %in% names(m.data)) cl_m$weights <- m.data[index, "(weights)"]
    eval(cl_m, envir = environment(stats::formula(model.m)))
  }

  new.fit.Y <- if (isFixest.y) {
    fixest_refit_boot(model.y, y.data, y_index)
  } else {
    cl_y <- stats::getCall(model.y)
    cl_y$data <- y.data[y_index, , drop = FALSE]
    if ("(weights)" %in% names(y.data)) cl_y$weights <- y.data[y_index, "(weights)"]
    eval(cl_y, envir = environment(stats::formula(model.y)))
  }

  # Predict group-level mediator on m.data (J rows)
  pred.m.t <- fixest_set_covariates(m.data, m.data, covariates)
  pred.m.c <- pred.m.t
  pred.m.t <- fixest_set_treat(pred.m.t, treat, cat.1, isFactorT, t.levels, treat_spec = treat_spec.m)
  pred.m.c <- fixest_set_treat(pred.m.c, treat, cat.0, isFactorT, t.levels, treat_spec = treat_spec.m)

  train_m <- m.data[index, , drop = FALSE]
  if (isFeols.m) {
    sig_m <- stats::sigma(new.fit.M)
    err_m <- stats::rnorm(n_m, mean = 0, sd = sig_m)
    PM1_grp <- fixest_predict_boot(new.fit.M, train_m, pred.m.t,
                                   treat_spec = treat_spec.m, treat_val = cat.1) + err_m
    PM0_grp <- fixest_predict_boot(new.fit.M, train_m, pred.m.c,
                                   treat_spec = treat_spec.m, treat_val = cat.0) + err_m
  } else if (isFepois.m) {
    mu1 <- fixest_predict_boot(new.fit.M, train_m, pred.m.t,
                               treat_spec = treat_spec.m, treat_val = cat.1)
    mu0 <- fixest_predict_boot(new.fit.M, train_m, pred.m.c,
                               treat_spec = treat_spec.m, treat_val = cat.0)
    PM1_grp <- PM0_grp <- rep(NA_real_, n_m)
    ok1 <- !is.na(mu1); ok0 <- !is.na(mu0)
    if (any(ok1)) PM1_grp[ok1] <- stats::rpois(sum(ok1), lambda = mu1[ok1])
    if (any(ok0)) PM0_grp[ok0] <- stats::rpois(sum(ok0), lambda = mu0[ok0])
  } else if (isGlm.m) {
    mu1 <- stats::predict(new.fit.M, type = "response", newdata = pred.m.t)
    mu0 <- stats::predict(new.fit.M, type = "response", newdata = pred.m.c)
    if (FamilyM == "poisson") {
      PM1_grp <- stats::rpois(n_m, lambda = mu1)
      PM0_grp <- stats::rpois(n_m, lambda = mu0)
    } else if (FamilyM == "binomial") {
      PM1_grp <- stats::rbinom(n_m, size = 1L, prob = mu1)
      PM0_grp <- stats::rbinom(n_m, size = 1L, prob = mu0)
    } else if (FamilyM == "gaussian") {
      sig_m <- sqrt(summary(new.fit.M)$dispersion)
      err_m <- stats::rnorm(n_m, mean = 0, sd = sig_m)
      PM1_grp <- mu1 + err_m
      PM0_grp <- mu0 + err_m
    } else {
      stop("unsupported glm family for group-level mediator bootstrap", call. = FALSE)
    }
  } else if (isLm.m) {
    sig_m <- summary(new.fit.M)$sigma
    err_m <- stats::rnorm(n_m, mean = 0, sd = sig_m)
    PM1_grp <- stats::predict(new.fit.M, type = "response", newdata = pred.m.t) + err_m
    PM0_grp <- stats::predict(new.fit.M, type = "response", newdata = pred.m.c) + err_m
  } else {
    stop("mediator model is not supported for group-level bootstrap", call. = FALSE)
  }

  # Broadcast J -> N onto y.data
  PM1 <- PM1_grp[map_m_to_y]
  PM0 <- PM0_grp[map_m_to_y]

  train_y <- y.data[y_index, , drop = FALSE]
  y_base <- fixest_set_covariates(y.data, y.data, covariates)

  pred_y_pair <- function(t_val, ctrl_val, m_vec) {
    df <- fixest_set_treat(y_base, treat, t_val, isFactorT, t.levels,
                           control = control, ctrl_val = ctrl_val,
                           treat_spec = treat_spec.y)
    if (isFactorM) {
      df[, mediator] <- factor(m_vec, levels = 1:m, labels = m.levels)
    } else {
      df[, mediator] <- m_vec
    }
    if (isFixest.y) {
      fixest_predict_boot(new.fit.Y, train_y, df, mediator_col = mediator,
                          treat_spec = treat_spec.y, treat_val = t_val)
    } else {
      as.numeric(stats::predict(new.fit.Y, type = "response", newdata = df))
    }
  }

  Y11 <- pred_y_pair(cat.1, cat.0, PM1)
  Y10 <- pred_y_pair(cat.1, cat.0, PM0)
  Y01 <- pred_y_pair(cat.0, cat.1, PM1)
  Y00 <- pred_y_pair(cat.0, cat.1, PM0)

  c(
    d1 = fixest_wmean_na(Y11 - Y10, weights),
    d0 = fixest_wmean_na(Y01 - Y00, weights),
    z1 = fixest_wmean_na(Y11 - Y01, weights),
    z0 = fixest_wmean_na(Y10 - Y00, weights)
  )
}

fixest_has_tm_interaction <- function(m, treat_spec, mediator) {
  t_parts <- if (is.list(treat_spec)) treat_spec$parts else fixest_split_colon(treat_spec)
  # Check coefficient names first (covers composite interactions and i())
  cf_names <- names(stats::coef(m))
  if (length(cf_names) > 0L) {
    hit_cf <- any(vapply(cf_names, function(cn) {
      cn_parts <- fixest_split_colon(cn)
      all(t_parts %in% cn_parts) && (mediator %in% cn_parts)
    }, logical(1)))
    if (hit_cf) return(TRUE)
  }
  lbls <- attr(stats::terms(m), "term.labels")
  if (length(lbls) == 0L) {
    return(FALSE)
  }
  t_base <- unique(fixest_part_base_var(t_parts))
  any(vapply(lbls, function(lbl) {
    vars <- tryCatch(all.vars(str2lang(lbl)), error = function(e) character(0))
    all(t_base %in% vars) && (mediator %in% vars)
  }, logical(1)))
}

fixest_wmean_na <- function(x, w) {
  ok <- !is.na(x)
  if (!any(ok)) {
    return(NA_real_)
  }
  stats::weighted.mean(x[ok], w[ok])
}
