#' helper: process a base covariate specification and ensure design columns exist in df
#' @keywords internal
process_cov <- function(base_cov, df) {
  miss <- length(base_cov) == 0 || (length(base_cov) == 1 && base_cov[1] == "")
  if (miss) {
    return(list(varnames = "", vnames = character(0), df = df))
  }
  
  fml <- as.formula(paste("~", paste(base_cov, collapse = "+")))
  vnames <- rownames(attr(terms(fml), "factors"))
  
  # QUICK PATH: if all covariates present in df and are numeric, avoid model.matrix
  cov_present <- base_cov %in% names(df)
  all_numeric <- FALSE
  if (all(cov_present)) {
    all_numeric <- all(vapply(df[base_cov], is.numeric, logical(1)))
  }
  
  if (all_numeric) {
    varnames <- base_cov
    return(list(varnames = varnames, vnames = vnames, df = df))
  }
  
  # FALLBACK: robust behavior via model.frame + model.matrix
  mf <- model.frame(fml, data = df, na.action = na.pass)
  mm <- model.matrix(fml, mf)
  colnames(mm) <- make.names(colnames(mm))
  varnames <- if (ncol(mm) > 1) colnames(mm)[-1] else character(0)
  
  missing_cols <- setdiff(varnames, names(df))
  if (length(missing_cols) > 0) {
    for (vn in missing_cols) df[[vn]] <- mm[, vn, drop = TRUE]
  }
  
  list(varnames = varnames, vnames = vnames, df = df)
}

summarize_missing_subjects <- function(data, id, treat, covariates, model,
                                       eligible = rep(TRUE, nrow(data)),
                                       included = NULL) {
  data <- as.data.frame(data)
  covariates <- unique(covariates[covariates != ""])
  eligible <- !is.na(eligible) & eligible &
    !is.na(data[[id]]) & !is.na(data[[treat]])
  predictors <- if (length(covariates)) {
    model.frame(as.formula(paste("~", paste(covariates, collapse = "+"))),
                data = data, na.action = na.pass)
  } else {
    data.frame(row.names = seq_len(nrow(data)))
  }
  missing <- lapply(predictors, function(values) {
    if (is.matrix(values)) !complete.cases(values) else is.na(values)
  })
  any_missing <- if (length(missing)) {
    Reduce(`|`, missing)
  } else {
    rep(FALSE, nrow(data))
  }
  if (is.null(included)) included <- !any_missing
  included <- !is.na(included) & included
  counts <- c(missing, list("Any covariate missing" = any_missing,
                            "Included in model" = included))
  arms <- unique(as.character(data[[treat]][!is.na(data[[treat]])]))
  rows <- lapply(arms, function(arm) {
    rows_in_arm <- eligible & as.character(data[[treat]]) == arm
    total <- length(unique(data[[id]][rows_in_arm]))
    count <- vapply(counts, function(selected) {
      length(unique(data[[id]][rows_in_arm & selected]))
    }, integer(1))
    result <- data.frame(model = model, arm = arm, predictor = names(counts),
                         n = unname(count), total = total,
                         pct = if (total > 0) 100 * count / total else NA_real_,
                         row.names = NULL, stringsAsFactors = FALSE)
    names(result)[2] <- treat
    result
  })
  if (length(rows)) do.call(rbind, rows) else NULL
}

summarize_model_subjects <- function(object) {
  settings <- object$settings
  if (is.null(settings$data)) return(NULL)
  data <- as.data.frame(settings$data)
  id <- settings$id
  treat <- settings$treat
  required <- unique(c(id, treat, settings$time,
                        settings$tstart, settings$tstop, settings$event,
                        settings$rx, settings$censor_time, settings$pd,
                        settings$swtrt))
  required <- required[required != ""]
  eligible <- complete.cases(data[, required, drop = FALSE])
  arms <- unique(as.character(data[[treat]][!is.na(data[[treat]])]))
  control <- as.character(object$event_summary[[treat]][
    object$event_summary$treated == 0])
  if (!length(control)) {
    control <- if (is.factor(data[[treat]])) {
      tail(levels(data[[treat]]), 1)
    } else if (setequal(arms, c("0", "1"))) {
      "0"
    } else {
      as.character(tail(sort(unique(data[[treat]])), 1))
    }
  }
  arms <- c(control, setdiff(arms, control))
  model_arms <- if (isTRUE(settings$swtrt_control_only)) control else arms
  rows <- list()
  add_model <- function(model, covariates, frames, candidates = eligible,
                         selected_arms = arms) {
    model_covariates <- covariates
    covariates <- unique(c(covariates, settings$stratum))
    covariates <- covariates[covariates != ""]
    variables <- if (length(covariates)) {
      all.vars(as.formula(paste("~", paste(covariates, collapse = "+"))))
    } else {
      character(0)
    }
    design_columns <- process_cov(model_covariates, data)$varnames
    included_ids <- unlist(lapply(frames, function(frame) {
      if (is.null(frame) || !(id %in% names(frame))) return(NULL)
      frame <- as.data.frame(frame)
      observed <- intersect(c(variables, design_columns), names(frame))
      as.character(frame[[id]][complete.cases(frame[, observed, drop = FALSE])])
    }), use.names = FALSE)
    result <- summarize_missing_subjects(
      data, id, treat, covariates, model, candidates,
      as.character(data[[id]]) %in% included_ids)
    if (!is.null(result)) {
      result <- result[result[[treat]] %in% selected_arms, , drop = FALSE]
      arm_order <- order(match(result[[treat]], selected_arms))
      result <- result[arm_order, , drop = FALSE]
      rows[[length(rows) + 1L]] <<- result
    }
  }
  model_data <- function(frames) lapply(frames, function(frame) frame$data)
  method <- class(object)[1]
  if (method == "rpsftm") {
    covariates <- if (settings$psi_test == "logrank") "" else settings$base_cov
    add_model("G-estimation", covariates, list(object$Sstar))
  } else if (method == "ipe") {
    add_model("AFT", settings$base_cov, list(object$data_aft))
  } else if (method == "tsesimp") {
    progressed <- data[[settings$pd]] == 1 | data[[settings$swtrt]] == 1
    add_model("AFT", settings$base2_cov, model_data(object$data_aft),
              eligible & progressed, model_arms)
  } else {
    end_time <- ave(data[[settings$tstop]], data[[id]], FUN = function(values) {
      if (all(is.na(values))) NA_real_ else max(values, na.rm = TRUE)
    })
    switching <- data[[settings$swtrt]] == 1
    before_switch <- data[[settings$tstart]] < data[[settings$swtrt_time]]
    before_end <- data[[settings$tstop]] < end_time
    if (method == "tsegest") {
      progressed <- data[[settings$pd]] == 1 | switching
      progression_time <- data[[settings$pd_time]]
      replace_progression <- switching &
        (data[[settings$pd]] == 0 | is.na(progression_time) |
         data[[settings$swtrt_time]] < progression_time)
      progression_time[!is.na(replace_progression) & replace_progression] <-
        data[[settings$swtrt_time]][!is.na(replace_progression) & replace_progression]
      candidates <- eligible & progressed &
        data[[settings$tstop]] >= progression_time &
        ((switching & before_switch) | (!switching & before_end))
      add_model("Null Cox", character(0), model_data(object$data_nullcox),
                candidates, model_arms)
      add_model("Switching", settings$conf_cov, model_data(object$data_logis),
                candidates, model_arms)
    } else {
      candidates <- eligible & ((switching & before_switch) |
        (!switching & (!isTRUE(settings$logistic_switching_model) | before_end)))
      add_model("Denominator", settings$denominator,
                model_data(object$data_switch), candidates, model_arms)
      if (isTRUE(settings$stabilized_weights)) {
        add_model("Numerator", settings$numerator,
                  model_data(object$data_switch), candidates, model_arms)
      }
    }
  }
  add_model("Outcome", settings$base_cov, list(object$data_outcome))
  result <- do.call(rbind, rows)
  if (method %in% c("tsesimp", "tsegest", "ipcw", "msm")) {
    result <- result[order(result$model == "Outcome",
                           match(result[[treat]], arms),
                           match(result$model, unique(result$model))), ,
                     drop = FALSE]
  }
  rownames(result) <- NULL
  result
}

print_model_subjects <- function(missingness, ..., split_outcome = FALSE) {
  if (is.null(missingness)) return(invisible(NULL))
  cat("\nModel covariate missingness (subjects)\n")
  missingness[["Subjects, n (%)"]] <- sprintf(
    "%d (%.1f%%)", missingness$n, missingness$pct)
  missingness$n <- NULL
  missingness$pct <- NULL
  if (split_outcome) {
    cat("\nEstimation models\n")
    estimation <- missingness[missingness$model != "Outcome", , drop = FALSE]
    estimation <- estimation[, c(2, 1, seq.int(3, ncol(estimation)))]
    print(estimation, row.names = FALSE, ...)
    cat("\nOutcome model\n")
    outcome <- missingness[missingness$model == "Outcome", , drop = FALSE]
    outcome$model <- NULL
    print(outcome, row.names = FALSE, ...)
  } else {
    print(missingness, row.names = FALSE, ...)
  }
  invisible(NULL)
}

print_missing_observations <- function(missingness, ...) {
  if (is.null(missingness)) return(invisible(NULL))
  if ("model" %in% names(missingness)) {
    missingness <- missingness[order(
      match(missingness[[1]], unique(missingness[[1]])),
      match(missingness$model, c("Denominator", "Numerator"))), , drop = FALSE]
  }
  missing_pct <- missingness$missing_pct
  missing_pct[is.nan(missing_pct)] <- NA_real_
  missingness[["Observations, n (%)"]] <- sprintf(
    "%d (%.1f%%)", missingness$missing, missing_pct)
  missingness$missing <- NULL
  missingness$missing_pct <- NULL
  print(missingness, row.names = FALSE, ...)
  invisible(NULL)
}

detect_time_varying_predictors <- function(covariates, data, id) {
  covariates <- covariates[covariates != ""]
  if (length(covariates) == 0 || is.null(data) || !(id %in% names(data))) {
    return(character(0))
  }

  detected <- unlist(lapply(covariates, function(covariate) {
    processed <- if (covariate %in% names(data)) {
      list(varnames = covariate, df = data)
    } else {
      process_cov(covariate, data)
    }
    processed$varnames[vapply(processed$varnames, function(predictor) {
      values_by_subject <- split(processed$df[[predictor]], processed$df[[id]])
      any(vapply(values_by_subject, function(values) {
        values <- values[!is.na(values)]
        length(unique(values)) > 1
      }, logical(1)))
    }, logical(1))]
  }), use.names = FALSE)
  unique(detected)
}


#' Append columns from B to A by keyed join (fast, data.table-based)
#'
#' A and B may be data.frame or data.table.
#' - If A is a data.table it will be modified by reference.
#' - If A is a data.frame a modified data.frame is returned.
#'
#' @param A left table (data.frame or data.table) — rows preserved/order preserved
#' @param B right table (data.frame or data.table) — must contain by_vars and new_vars
#' @param by_vars character vector of join columns (e.g. c("id","tstart","tstop"))
#' @param new_vars character vector of column names from B to append to A
#' @param overwrite logical: if TRUE, overwrite any existing columns in A 
#'   with same avar names (default TRUE)
#' @param first_match logical: if TRUE use first match when B has duplicate keys; 
#'   if FALSE, error on duplicates
#' @return If A was a data.frame, returns modified data.frame; if A was 
#'   data.table returns invisible(NULL).
#' @keywords internal
merge_append <- function(A, B, by_vars, new_vars,
                         overwrite = TRUE, first_match = TRUE) {
  if (!requireNamespace("data.table", quietly = TRUE)) {
    stop("data.table is required")
  }
  dt <- data.table::as.data.table
  
  # prepare B: select only required columns to reduce memory
  if (!all(by_vars %in% colnames(B))) stop("Some by_vars not in B")
  if (!all(new_vars %in% colnames(B))) stop("Some new_vars not in B")
  Bdt <- dt(B)[, c(by_vars, new_vars), with = FALSE]
  
  # set key on B for extremely fast lookup (by reference)
  data.table::setkeyv(Bdt, by_vars)
  
  # prepare A (remember whether original was data.table)
  A_is_dt <- data.table::is.data.table(A)
  Adt <- if (A_is_dt) A else dt(A)
  
  # optional duplicate check on B: if first_match=FALSE error when duplicates in B
  if (!first_match) {
    dup_keys <- Bdt[duplicated(Bdt, by = by_vars), .N, by = by_vars]
    if (nrow(dup_keys) > 0) stop(paste("Duplicate keys found in B for join;",
                                       "set first_match=TRUE to allow first-match"))
  }
  
  # perform keyed join: Bdt[Adt] returns rows aligned to Adt (keeps Adt order)
  # For speed we only need the new_vars from the join result.
  joined <- Bdt[Adt, on = by_vars, nomatch = NA, mult = "first"]
  
  # If A already contains any of new_vars and overwrite == FALSE, skip those
  if (!overwrite) {
    new_vars_to_assign <- setdiff(new_vars, intersect(new_vars, colnames(Adt)))
  } else {
    new_vars_to_assign <- new_vars
  }
  
  # Assign columns into Adt by reference (fast)
  for (col in new_vars_to_assign) {
    # if the column name already exists in Adt and overwrite==TRUE, we replace it
    # joined[[col]] has the values aligned to Adt rows
    Adt[, (col) := joined[[col]]]
  }
  
  # If input A was data.frame, return modified data.frame; 
  # if data.table, we modified by-ref
  if (!A_is_dt) {
    # convert back to data.frame
    return(as.data.frame(Adt))
  } else {
    invisible(NULL)
  }
}

