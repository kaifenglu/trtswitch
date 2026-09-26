#' @title Plot method for rpsftm objects
#' @description Generate a Z-plot and Kaplan-Meier (KM) plots of the
#' counterfactual untreated and unswitched outcomes of a rpsftm object.
#'
#' @param x An object of class \code{rpsftm}.
#' @param time_unit The time unit used in the input data.
#'   Options are "day" (default), "week", "month", or "year".
#' @param show_hr Logical; whether to show hazard ratio on the KM plot.
#'   Default is TRUE.
#' @param show_risk Logical; whether to show number at risk table
#'   below the KM plot. Default is TRUE.
#' @param ... Ensures that all arguments starting from "..." are named.
#'
#' @return A list of ggplot2 objects: \code{p_z} for the Z-plot,
#' \code{p_kmstar} for counterfactual untreated outcomes, and \code{p_km}
#' for counterfactual unswitched outcomes. KM plots are omitted when their
#' corresponding estimates are unavailable.
#'
#' @keywords internal
#'
#' @author Kaifeng Lu, \email{kaifenglu@@gmail.com}
#'
#' @method plot rpsftm
#' @export
plot.rpsftm <- function(x, time_unit = "day", 
                        show_hr = TRUE, show_risk = TRUE, ...) {
  if (!inherits(x, "rpsftm")) {
    stop("x must be of class 'rpsftm'")
  }
  
  alpha <- x$settings$alpha
  conflev <- 100*(1 - alpha)
  treat_var <- x$settings$treat
  
  # --- Z-plot ---
  linetype <- c("solid", "dashed", "dashed")
  limits <- range(x$eval_z$Z)
  yintercept <- c(0, qnorm(alpha/2), qnorm(1-alpha/2))
  yindex <- yintercept >= limits[1] & yintercept <= limits[2]
  
  xintercept <- c(x$psi, x$psi_CI)
  xindex <- !is.na(xintercept) & xintercept >= x$settings$low_psi & 
    xintercept <= x$settings$hi_psi
  
  p_z <- ggplot2::ggplot(x$eval_z, ggplot2::aes(x = .data$psi, y = .data$Z)) +
    ggplot2::geom_line() +
    ggplot2::geom_hline(
      yintercept = yintercept[yindex], 
      linetype = linetype[yindex]) + 
    ggplot2::geom_vline(
      xintercept = xintercept[xindex], 
      linetype = linetype[xindex]) + 
    ggplot2::labs(
      x = expression(paste("Causal parameter ", psi)), 
      y = expression(paste("Z-statistic ", Z(psi))),
      caption = bquote(
        "Estimate of " * psi == .(sprintf("%.3f", x$psi)) *
          " (" * .(sprintf("%.0f", conflev)) * "% CI: " *
          .(sprintf("%.3f", x$psi_CI[1])) * ", " *
          .(sprintf("%.3f", x$psi_CI[2])) * ")")) + 
    ggplot2::theme_bw() +
    ggplot2::theme(plot.caption = ggplot2::element_text(hjust = 0))

  # --- Kaplan-Meier plot for counterfactual untreated outcomes ---
  p_kmstar <- NULL
  if (!is.null(x$kmstar) && nrow(x$kmstar) > 0) {
    treatment_labels <- c("Treatment", "Control")
    if (!is.null(x$km_outcome) && nrow(x$km_outcome) > 0) {
      treatment_values <- x$km_outcome[[treat_var]]
      if (is.factor(treatment_values)) {
        treatment_labels <- levels(treatment_values)
      } else if (!(is.numeric(treatment_values) &&
                   all(treatment_values %in% c(0, 1)))) {
        treatment_labels <- levels(factor(treatment_values))
      }
    }

    df_star <- x$kmstar
    if (time_unit == "day") {
      df_star$month <- df_star$time / 30.4375
    } else if (time_unit == "week") {
      df_star$month <- df_star$time / 4.3482
    } else if (time_unit == "month") {
      df_star$month <- df_star$time
    } else if (time_unit == "year") {
      df_star$month <- df_star$time * 12
    } else {
      stop("time_unit must be one of 'day', 'week', 'month', or 'year'")
    }

    df_star$randomized_arm <- factor(
      df_star$treated, levels = c(1, 0), labels = treatment_labels)

    p_kmstar <- ggplot2::ggplot(
      df_star,
      ggplot2::aes(
        x = .data$month, y = .data$surv,
        group = .data$randomized_arm, colour = .data$randomized_arm
      )) +
      ggplot2::geom_step() +
      ggplot2::scale_x_continuous(n.breaks = 11) +
      ggplot2::scale_y_continuous(limits = c(0, 1)) +
      ggplot2::labs(
        x = "Months", y = "Survival Probability",
        title = "Kaplan-Meier Curves for Counterfactual Untreated Outcomes"
      ) +
      ggplot2::theme_bw() +
      ggplot2::theme(
        plot.title = ggplot2::element_text(hjust = 0.5),
        legend.title = ggplot2::element_blank(),
        panel.grid.minor.x = ggplot2::element_blank(),
        plot.margin = ggplot2::margin(t = 2, r = 5, b = 0, l = 20)
      )

  }

  # --- Kaplan-Meier plot for counterfactual unswitched outcomes ---
  if (!is.null(x$km_outcome) && nrow(x$km_outcome) > 0) {
    df <- x$km_outcome
    if (time_unit == "day") {
      df$month <- df$time / 30.4375
    } else if (time_unit == "week") {
      df$month <- df$time / 4.3482
    } else if (time_unit == "month") {
      df$month <- df$time
    } else if (time_unit == "year") {
      df$month <- df$time * 12
    } else {
      stop("time_unit must be one of 'day', 'week', 'month', or 'year'")
    }
    
    if (!is.factor(df[[treat_var]])) {
      if (is.numeric(df[[treat_var]]) && all(df[[treat_var]] %in% c(0, 1))) {
        df[[treat_var]] <- factor(df[[treat_var]], levels = c(1, 0),
                                  labels = c("Treatment", "Control"))
      } else {
        df[[treat_var]] <- factor(df[[treat_var]])
      }
    }
    
    min_surv <- data.table::data.table(df)[, min(get("surv")), 
                                           by = treat_var][, get("V1")]
    
    p_km <- ggplot2::ggplot(
      df, ggplot2::aes(x = .data$month, y = .data$surv, 
                       group = .data[[treat_var]], 
                       colour = .data[[treat_var]])) +
      ggplot2::geom_step() +
      ggplot2::scale_x_continuous(n.breaks = 11) +
      ggplot2::scale_y_continuous(limits = c(0, 1)) +
      ggplot2::labs(
        x = "Months", y = "Survival Probability",
        title = "Kaplan-Meier Curves for Counterfactual Unswitched Outcomes") + 
      ggplot2::theme_bw() + 
      ggplot2::theme(
        plot.title = ggplot2::element_text(hjust = 0.5),
        legend.title = ggplot2::element_blank(),
        panel.grid.minor.x = ggplot2::element_blank(),
        plot.margin = ggplot2::margin(t = 2, r = 5, b = 0, l = 20))
    
    legend_position <- if (max(min_surv) < 0.5) {
      c(0.7, 0.85)
    } else {
      c(0.15, 0.25)
    }
    p_km <- p_km + ggplot2::theme(legend.position = legend_position)
    if (!is.null(p_kmstar)) {
      p_kmstar <- p_kmstar +
        ggplot2::theme(legend.position = legend_position)
    }
    
    # add hazard ratio to plot
    if (show_hr) {
      if (max(min_surv) < 0.5) {
        p_km <- p_km  + 
          ggplot2::annotate(
            "text", x = 0.6*max(df$month), y = 0.7, hjust = 0,
            label = sprintf("HR = %.3f (%.0f%% CI: %.3f, %.3f)", 
                            x$hr, conflev, x$hr_CI[1], x$hr_CI[2]),
            size = 3.5, color = "black"
          )
      } else {
        p_km <- p_km  + 
          ggplot2::annotate(
            "text", x = 0, y = 0, hjust = 0,
            label = sprintf("HR = %.3f (%.0f%% CI: %.3f, %.3f)", 
                            x$hr, conflev, x$hr_CI[1], x$hr_CI[2]),
            size = 3.5, color = "black"
          )
      }
    }
    
    # add number at risk table below plot
    if (show_risk) {
      xbreaks <- ggplot2::ggplot_build(p_km)$layout$panel_params[[1]]$x$breaks
      xbreaks <- xbreaks[!is.na(xbreaks)]
      limits <- c(min(xbreaks), max(max(xbreaks), max(df$month)))
      
      # --- Compute number at risk at or before each tick ---
      tablist <- lapply(0:1, function(h) {
        t <- df$month[df$treated == h]
        n <- df$nrisk[df$treated == h]
        
        idx <- pmax(findInterval(xbreaks, t), 1L)
        atrisk <- n[idx]
        atrisk[xbreaks > max(t)] <- 0
        
        df1 <- data.frame(time = xbreaks, atrisk = atrisk)
        df1[[treat_var]] <- df[[treat_var]][df$treated == h][1]
        df1
      })
      
      df_risk <- do.call(rbind, tablist)
      df_risk[[treat_var]] <- factor(df_risk[[treat_var]],
                                     levels = levels(df[[treat_var]]))
      
      # --- Create number at risk plot ---
      p_risk <- ggplot2::ggplot(
        df_risk, ggplot2::aes(x = .data$time, y = .data[[treat_var]], 
                              label = .data$atrisk, 
                              colour = .data[[treat_var]])) +
        ggplot2::geom_text(size = 3.2, na.rm = TRUE) +
        ggplot2::scale_x_continuous(breaks = xbreaks, limits = range(xbreaks)) +
        ggplot2::scale_y_discrete(limits = rev(levels(df_risk[[treat_var]]))) +
        ggplot2::coord_cartesian(clip = "off") + 
        ggplot2::theme_minimal() +
        ggplot2::theme(
          axis.title = ggplot2::element_blank(),
          axis.text.x = ggplot2::element_blank(),
          axis.ticks = ggplot2::element_blank(),
          legend.position = "none",
          panel.grid = ggplot2::element_blank(),
          plot.margin = ggplot2::margin(t = 6, r = 5, b = 0, l = 20)) + 
        ggplot2::annotate(
          "text", x = min(xbreaks), y = 3,
          label = "No. of Subjects at Risk", size = 4, hjust = 0.5)
      
      suppressMessages({ 
        p_km <- p_km +
          ggplot2::scale_x_continuous(
            breaks = xbreaks, limits = limits, expand = c(0.05, 0))
        
        p_risk <- p_risk +
          ggplot2::scale_x_continuous(
            breaks = xbreaks, limits = limits, expand = c(0.05, 0))
      })
      
      # 2. Align plots using align_plots()
      aligned <- cowplot::align_plots(p_km, p_risk, align = "v", axis = "lr")
      
      # 3. Combine with plot_grid()
      p_km <- cowplot::plot_grid(aligned[[1]], aligned[[2]], ncol = 1, 
                                 rel_heights = c(4, 0.6))    
    }
    
    list(p_z = p_z, p_kmstar = p_kmstar, p_km = p_km)
  } else if (!is.null(p_kmstar)) {
    list(p_z = p_z, p_kmstar = p_kmstar)
  } else {
    p_z
  }
}
