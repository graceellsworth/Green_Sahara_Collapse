# Load libraries
library(dplyr)
library(tidyr)
library(ggplot2)
library(segmented)
library(future)
library(future.apply)
library(pracma)   
library(purrr) 
library(ade4)     
library(adespatial) 
library(spdep)  
library(ncdf4)
library(patchwork)
library(ggh4x)

# Version of R
getRversion()
#‘4.4.2’

# What is the version of segmented package
packageVersion("segmented")
# ‘2.1.4’

# What is the version of pracma package
packageVersion("pracma")
# ‘2.4.4’

# What is the version of adespatial package
packageVersion("adespatial")
# ‘0.3.28’

# What is the version of ade4 package
packageVersion("ade4")
# ‘1.7.23’

# What is the version of geosphere package
packageVersion("geosphere")
# '1.5.20’

# Read in full forward data file
df <- read.csv("Green_sahara_collapse/Input data/forward_full_dataset.csv")
tail(df)
head(df)

# Remove spin up period, first 250 years (2.5% of time series)
df<-subset(df, time_bp<8750)
head(df)

# Convert to C
df$temp <- df$temp - 273.15

# Convert to mm/day
df$precip <- df$precip * 86400

df_mean_veg <- df %>%
  group_by(time_bp) %>%
  summarise(
    mean_veg_cover = mean(veg_cover, na.rm = TRUE)
  ) %>%
  arrange(time_bp)

ggplot(df_mean_veg, aes(x = time_bp, y = mean_veg_cover)) +
  geom_line(color = "black") +
  scale_x_reverse() +
  theme_minimal() +
  labs(
    x = "Time (years BP)",
    y = "Mean Vegetation Cover"
  )

# Read in full reverse data file
df_reverse <- read.csv("Green_sahara_collapse2/Input data/reverse_full_dataset.csv")
head(df_reverse)
range(df_reverse$time_bp)

# Convert to C
df_reverse$temp <- df_reverse$temp - 273.15

# Convert to mm/day
df_reverse$precip <- df_reverse$precip * 86400

# Remove spin up period, first 100 years (1.1% of time series)
# Reversed time series starts at 9,000 BP
df_reverse<-subset(df_reverse, time_bp<8750)
head(df_reverse)

df_mean_veg <- df_reverse %>%
  group_by(time_bp) %>%
  summarise(
    mean_veg_cover = mean(veg_cover, na.rm = TRUE)
  ) %>%
  arrange(time_bp)

ggplot(df_mean_veg, aes(x = time_bp, y = mean_veg_cover)) +
  geom_line(color = "black") +
  scale_x_reverse() +
  theme_minimal() +
  labs(
    x = "Time (years BP)",
    y = "Mean Vegetation Cover"
  )

#############################################################
# Per-unit-time and per-unit-stress breakpoint functions

# Breakpoint function
fit_best_segmented_model <- function(x, y, max_breakpoints = 2, criterion = c("BIC", "AIC")) {
  criterion <- match.arg(criterion)
  data <- data.frame(x = x, y = y)
  
  results <- list()
  crit_vals <- c()
  
  fit0 <- lm(y ~ x, data = data)
  results[[1]] <- fit0
  crit_vals[1] <- if (criterion == "BIC") BIC(fit0) else AIC(fit0)
  
  for (n_break in 1:max_breakpoints) {
    tryCatch({
      fit_init <- lm(y ~ x, data = data)
      fit_seg <- segmented(fit_init, seg.Z = ~x, npsi = n_break, control = seg.control(display = FALSE))
      results[[n_break + 1]] <- fit_seg
      crit_vals[n_break + 1] <- if (criterion == "BIC") BIC(fit_seg) else AIC(fit_seg)
    }, error = function(e) {
      results[[n_break + 1]] <- NULL
      crit_vals[n_break + 1] <- Inf
    })
  }
  
  best_index <- which.min(crit_vals)
  best_model <- results[[best_index]]
  
  breakpoints <- if (inherits(best_model, "segmented")) {
    as.numeric(best_model$psi[, "Est."])
  } else {
    numeric(0)
  }
  
  return(list(
    best_model = best_model,
    best_index = best_index - 1,
    all_models = results,
    criterion_values = crit_vals,
    breakpoints = breakpoints
  ))
}

# Plotting function (per-unit-time, uses geom_line):
plot_segmented_gg_time <- function(x, y, model_result, save_path = NULL, 
                                   x_lab = "x", y_lab = "y", plot_title = NULL, 
                                   y_limits = NULL,
                                   x_limits = NULL) {
  data <- data.frame(x = x, y = y)
  best_model <- model_result$best_model
  
  data$y_pred <- if (inherits(best_model, "segmented")) {
    predict(best_model)
  } else {
    predict(best_model, newdata = data)
  }
  
  breakpoints <- model_result$breakpoints
  bp_df_cut <- data.frame(time_bp = breakpoints)
  
  # Use provided title or default
  if (is.null(plot_title)) {
    plot_title <- paste("Best Model with", model_result$best_index, "Breakpoint(s)")
  }
  
  p <- ggplot(data, aes(x = x, y = y)) +
    geom_line(color = "black", alpha = 0.6) +
    geom_line(aes(y = y_pred), color = "blue", size = 1) +
    theme_minimal(base_size = 14) +
    scale_x_reverse() +
    labs(
      title = plot_title,
      x = x_lab,
      y = y_lab
    )
  
  # Add breakpoints
  if (nrow(bp_df_cut) > 0) {
    p <- p +
      geom_vline(data = bp_df_cut, aes(xintercept = time_bp), linetype = "dashed", color = "red") +
      geom_text(data = bp_df_cut, aes(x = time_bp, y = max(data$y), label = round(time_bp, 1)),
                vjust = -0.5, color = "red", size = 4)
  }
  
  # Add y-axis limits if provided
  if (!is.null(y_limits)) {
    p <- p + coord_cartesian(ylim = y_limits)
  }
  
  # Print and save
  print(p)
  
  if (!is.null(save_path)) {
    # Create directory if it doesn't exist
    save_dir <- dirname(save_path)
    
    if (!dir.exists(save_dir)) {
      dir.create(save_dir, recursive = TRUE)
    }
    
    ggsave(save_path, plot = p, width = 8, height = 5)
  }
}

# Plotting function (per-unit-stress, uses geom_point):
plot_segmented_gg_stress <- function(x, y, model_result, save_path = NULL, 
                                     x_lab = "x", y_lab = "y", plot_title = NULL, 
                                     x_limits = NULL, y_limits = NULL) {
  data <- data.frame(x = x, y = y)
  best_model <- model_result$best_model
  
  data$y_pred <- if (inherits(best_model, "segmented")) {
    predict(best_model)
  } else {
    predict(best_model, newdata = data)
  }
  
  breakpoints <- model_result$breakpoints
  bp_df <- data.frame(time_bp = breakpoints)
  
  # Default title
  if (is.null(plot_title)) {
    plot_title <- paste("Best Model with", model_result$best_index, "Breakpoint(s)")
  }
  
  # Format breakpoints as strings: scientific notation if very small
  format_bp_label <- function(x) {
    if (is.na(x)) return(NA_character_)
    if (abs(x) < 0.01) {
      formatC(x, format = "e", digits = 2)  # scientific notation for small values
    } else {
      sprintf("%.2f", x)  # 2 decimal places otherwise
    }
  }
  
  bp_df$label <- sapply(bp_df$time_bp, format_bp_label)
  
  # Build plot
  p <- ggplot(data, aes(x = x, y = y)) +
    geom_point(color = "black", alpha = 0.6) +
    geom_line(aes(y = y_pred), color = "blue", size = 1) +
    theme_minimal(base_size = 14) +
    labs(title = plot_title, x = x_lab, y = y_lab)
  
  # Add breakpoints
  if (nrow(bp_df) > 0 && !all(is.na(bp_df$time_bp))) {
    p <- p +
      geom_vline(data = bp_df, aes(xintercept = time_bp), linetype = "dashed", color = "red") +
      geom_text(data = bp_df, aes(x = time_bp, y = max(data$y), label = label),
                vjust = -0.5, color = "red", size = 4, parse = FALSE)
  }
  
  # Apply axis limits
  if (!is.null(x_limits) || !is.null(y_limits)) {
    p <- p + coord_cartesian(xlim = x_limits, ylim = y_limits)
  }
  
  print(p)
  
  if (!is.null(save_path)) {
    # Create directory if it doesn't exist
    save_dir <- dirname(save_path)
    
    if (!dir.exists(save_dir)) {
      dir.create(save_dir, recursive = TRUE)
    }
    
    ggsave(save_path, plot = p, width = 8, height = 5)
  }
}

# Optional plotting option on top of raw data
plot_segmented_with_raw_data <- function(raw_data, model_result,
                                         save_path = NULL,
                                         x_var = time_bp,
                                         y_var = veg_cover,
                                         x_lab = "Time (years BP)",
                                         y_lab = "Vegetation Cover",
                                         plot_title = NULL,
                                         x_limits = NULL,
                                         y_limits = NULL) {
  
  best_model <- model_result$best_model
  
  # Extract selected variables and rename them to x and y
  raw_plot_data <- raw_data %>%
    dplyr::select(
      x = {{ x_var }},
      y = {{ y_var }}
    ) %>%
    dplyr::filter(!is.na(x), !is.na(y)) %>%
    dplyr::arrange(x)
  
  # Generate a smooth prediction line from the fitted model
  prediction_data <- data.frame(
    x = seq(
      min(raw_plot_data$x),
      max(raw_plot_data$x),
      length.out = 500
    )
  )
  
  prediction_data$y_pred <- predict(
    best_model,
    newdata = prediction_data
  )
  
  if (is.null(plot_title)) {
    plot_title <- paste(
      "Full Area: Segmented Model with",
      model_result$best_index,
      "Breakpoint(s)"
    )
  }
  
  # Build plot
  p <- ggplot() +
    
    # Raw observations
    geom_point(
      data = raw_plot_data,
      aes(x = x, y = y),
      color = "grey60",
      alpha = 0.3,
      size = 1
    ) +
    
    # Segmented model
    geom_line(
      data = prediction_data,
      aes(x = x, y = y_pred),
      color = "black",
      linewidth = 1.2
    ) +
    
    theme_minimal(base_size = 14) +
    scale_x_reverse() +
    labs(
      title = plot_title,
      x = x_lab,
      y = y_lab
    )
  
  # Apply axis limits
  if (!is.null(x_limits) || !is.null(y_limits)) {
    p <- p + coord_cartesian(
      xlim = x_limits,
      ylim = y_limits
    )
  }
  
  print(p)
  
  # Save plot if requested
  if (!is.null(save_path)) {
    save_dir <- dirname(save_path)
    
    if (!dir.exists(save_dir)) {
      dir.create(save_dir, recursive = TRUE)
    }
    
    ggsave(save_path, plot = p, width = 8, height = 5)
  }
  
  return(p)
}

#################################################################################
#################################################################################
# Per-unit-time breakpoints
# Vegetation cover by time

# List of only land grid cells
land_grid_cells <- c(4, 5, 6, 7, 10, 11, 12, 13, 14, 17, 18, 19,
                     20, 21, 23, 24, 25, 26, 27, 28, 30,
                     31, 32, 33, 34, 35)

# Filter df to only include land grid cells
df_veg_time <- df %>%
  dplyr::filter(grid_id %in% land_grid_cells) %>%
  dplyr::filter(!is.na(veg_cover)) %>%
  arrange(time_bp)

# Group by time step (full area mean)
df_veg_time_full_area <- df_veg_time %>%
  group_by(time_bp) %>%
  summarise(
    mean_veg_cover = mean(veg_cover, na.rm = TRUE)
  ) %>%
  arrange(time_bp)

y_limits_veg_time <- range(df_veg_time$veg_cover, na.rm=TRUE)
x_limits_veg_time <- range(df_veg_time$time_bp, na.rm=TRUE)

# Full area 2 breakpoints
result_full_area_veg_time_2bp <- fit_best_segmented_model(
  df_veg_time_full_area$time_bp,
  df_veg_time_full_area$mean_veg_cover,
  max_breakpoints = 2,
  criterion = "BIC"
)

plot_segmented_gg_time(
  df_veg_time_full_area$time_bp,
  df_veg_time_full_area$mean_veg_cover,
  result_full_area_veg_time_2bp,
  save_path = "Green_sahara_collapse/Outputs/Time/veg2/veg_by_time_2bp_full_area.png",
  x_lab = "Time (years BP)",
  y_lab = "Mean Vegetation Cover",
  x_limits = x_limits_veg_time,
  y_limits = y_limits_veg_time
)

# Plot an optional full area veg cover over time, 2 breakpoints
  # where segmented model is plotted on top of raw data
plot_segmented_with_raw_data(
  raw_data = df_veg_time_full_area,
  model_result = result_full_area_veg_time_2bp,
  save_path = "Green_sahara_collapse/Outputs/Time/veg2/veg_by_time_2bp_full_area_raw.png",
  y_var=mean_veg_cover,
  x_var=time_bp,
  x_lab = "Time (years BP)",
  y_lab = "Mean Vegetation Cover",
  plot_title = "Full Area Vegetation Cover",
  x_limits = x_limits_veg_time,
  y_limits = y_limits_veg_time
)

write.csv(
  if(length(result_full_area_veg_time_2bp$breakpoints)==0)
    data.frame(n_breakpoints=0, time_bp=NA_real_)
  else
    data.frame(n_breakpoints=length(result_full_area_veg_time_2bp$breakpoints),
               time_bp=result_full_area_veg_time_2bp$breakpoints),
  file="Green_sahara_collapse/Outputs/Time/veg2/veg_by_time_2bp_full_area_summary.csv",
  row.names=FALSE
)

# Individual grid cells 2 breakpoints
process_veg_time_grid <- function(grid_data, grid_id) {
  clean_data <- grid_data %>% arrange(time_bp)
  if(nrow(clean_data) < 2) return(NULL)
  
  result <- fit_best_segmented_model(
    clean_data$time_bp,
    clean_data$veg_cover,
    max_breakpoints = 2,
    criterion = "BIC"
  )
  
  bp_summary <- if(length(result$breakpoints) == 0) {
    data.frame(grid_id=grid_id, n_breakpoints=0, time_bp=NA_real_)
  } else {
    data.frame(grid_id=grid_id,
               n_breakpoints=length(result$breakpoints),
               time_bp=result$breakpoints)
  }
  
  plot_segmented_gg_time(
    clean_data$time_bp,
    clean_data$veg_cover,
    result,
    save_path=paste0("Green_sahara_collapse/Outputs/Time/veg2/", grid_id, "_veg_by_time_2bp.png"),
    x_lab="Time (years BP)",
    y_lab="Vegetation Cover",
    y_limits=y_limits_veg_time,
    x_limits=x_limits_veg_time,
    plot_title=paste("Grid", grid_id, "- 2 Breakpoints")
  )
  
  return(bp_summary)
}

veg_time_grid_list <- split(df_veg_time, df_veg_time$grid_id)

# Parallel processing 
plan(multisession, workers = 5)
options(future.globals.maxSize = 4 * 1024^3)

all_grids_veg_time_2bp <- future_lapply(
  names(veg_time_grid_list),
  function(gid) process_veg_time_grid(veg_time_grid_list[[gid]], gid)
)

all_grids_veg_time_2bp_df <- do.call(rbind, all_grids_veg_time_2bp)

write.csv(
  all_grids_veg_time_2bp_df,
  file="Green_sahara_collapse/Outputs/Time/veg2/all_grids_veg_by_time_2bp_summary.csv",
  row.names=FALSE
)

# Full area 1 breakpoint
result_full_area_veg_time_1bp <- fit_best_segmented_model(
  df_veg_time_full_area$time_bp,
  df_veg_time_full_area$mean_veg_cover,
  max_breakpoints = 1,
  criterion = "BIC"
)

plot_segmented_gg_time(
  df_veg_time_full_area$time_bp,
  df_veg_time_full_area$mean_veg_cover,
  result_full_area_veg_time_1bp,
  save_path="Green_sahara_collapse/Outputs/Time/veg1/veg_by_time_1bp_full_area.png",
  x_lab="Time (years BP)",
  y_lab="Mean Vegetation Cover",
  x_limits=x_limits_veg_time,
  y_limits=y_limits_veg_time
)

# Plot an optional full area veg cover over time, 1 breakpoint
  # where segmented model is plotted on top of raw data
plot_segmented_with_raw_data(
  raw_data = df_veg_time_full_area,
  model_result = result_full_area_veg_time_1bp,
  save_path = "Green_sahara_collapse/Outputs/Time/veg1/veg_by_time_1bp_full_area_raw.png",
  y_var=mean_veg_cover,
  x_var=time_bp,
  x_lab = "Time (years BP)",
  y_lab = "Mean Vegetation Cover",
  plot_title = "Full Area Vegetation Cover",
  x_limits = x_limits_veg_time,
  y_limits = y_limits_veg_time
)

write.csv(
  if(length(result_full_area_veg_time_1bp$breakpoints)==0)
    data.frame(n_breakpoints=0, time_bp=NA_real_)
  else
    data.frame(n_breakpoints=length(result_full_area_veg_time_1bp$breakpoints),
               time_bp=result_full_area_veg_time_1bp$breakpoints),
  file="Green_sahara_collapse/Outputs/Time/veg1/veg_by_time_1bp_full_area_summary.csv",
  row.names=FALSE
)

# Individual grid cells 1 breakpoint
process_veg_time_grid_1bp <- function(grid_data, grid_id) {
  clean_data <- grid_data %>% arrange(time_bp)
  if(nrow(clean_data) < 2) return(NULL)
  
  result <- fit_best_segmented_model(
    clean_data$time_bp,
    clean_data$veg_cover,
    max_breakpoints = 1,
    criterion = "BIC"
  )
  
  bp_summary <- if(length(result$breakpoints) == 0) {
    data.frame(grid_id=grid_id, n_breakpoints=0, time_bp=NA_real_)
  } else {
    data.frame(grid_id=grid_id,
               n_breakpoints=length(result$breakpoints),
               time_bp=result$breakpoints)
  }
  
  plot_segmented_gg_time(
    clean_data$time_bp,
    clean_data$veg_cover,
    result,
    save_path=paste0("Green_sahara_collapse/Outputs/Time/veg1/", grid_id, "_veg_by_time_1bp.png"),
    x_lab="Time (years BP)",
    y_lab="Vegetation Cover",
    y_limits=y_limits_veg_time,
    x_limits=x_limits_veg_time,
    plot_title=paste("Grid", grid_id, "- 1 Breakpoint")
  )
  
  return(bp_summary)
}

all_grids_veg_time_1bp <- future_lapply(
  names(veg_time_grid_list),
  function(gid) process_veg_time_grid_1bp(veg_time_grid_list[[gid]], gid)
)

all_grids_veg_time_1bp_df <- do.call(rbind, all_grids_veg_time_1bp)

write.csv(
  all_grids_veg_time_1bp_df,
  file="Green_sahara_collapse/Outputs/Time/veg1/all_grids_veg_by_time_1bp_summary.csv",
  row.names=FALSE
)

# Create a combined "megaplot" with 26 panels for SI
predict_segmented <- function(data, model_result) {
  best_model <- model_result$best_model
  
  data <- data %>% arrange(time_bp)
  
  data$y_pred <- if (inherits(best_model, "segmented")) {
    predict(best_model)
  } else {
    predict(best_model, newdata = data)
  }
  
  return(data.frame(
    time_bp = data$time_bp,
    y = data$veg_cover,
    y_pred = data$y_pred
  ))
}

grid_coords <- df_veg_time %>%
  dplyr::select(grid_id, lat, lon) %>%
  dplyr::distinct()

run_time_megaplot <- function(df, max_breakpoints, out_path) {
  
  grid_list <- split(df, df$grid_id)
  
  plan(multisession, workers = 5)
  
  results <- future_lapply(names(grid_list), function(gid) {
    
    grid_data <- grid_list[[gid]] %>% arrange(time_bp)
    
    if (nrow(grid_data) < 2) return(NULL)
    
    model <- fit_best_segmented_model(
      grid_data$time_bp,
      grid_data$veg_cover,
      max_breakpoints = max_breakpoints,
      criterion = "BIC"
    )
    
    pred_df <- predict_segmented(grid_data, model)
    
    pred_df$grid_id <- as.numeric(gid)
    
    return(pred_df)
  })
  
  plan(sequential)
  
  results <- Filter(Negate(is.null), results)
  
  plot_data <- bind_rows(results)
  
  # Join coordinates 
  plot_data <- plot_data %>%
    left_join(grid_coords, by = "grid_id")
  
  plot_data$lat <- factor(
    plot_data$lat,
    levels = rev(sort(unique(plot_data$lat)))
  )
  
  # Build mega plot
  p <- ggplot(plot_data, aes(x = time_bp)) +
    
    geom_line(aes(y = y_pred),
              color = "black",
              size = 0.7) +
    
    scale_x_reverse(
      breaks = seq(0, 10000, by = 2000),
      labels = function(x) x / 1000
    ) +
    
    facet_grid(lat ~ lon) +
    
    coord_cartesian(
      xlim = range(plot_data$time_bp, na.rm = TRUE),
      ylim = range(plot_data$y, na.rm = TRUE)
    ) +
    
    theme_minimal(base_size = 15) +
    
    theme(
      strip.text = element_blank(),
      legend.position = "none"
    ) +
    
    labs(
      x = "Time (kyr BP)",
      y = "Vegetation Cover"
    )
  
  ggsave(out_path, p, width = 12, height = 10)
  
  # Save plot data
  write.csv(
    plot_data,
    paste0(out_path, "_plot_data.csv"),
    row.names = FALSE
  )
}

# Run for 2 breakpoints, create megaplot
run_time_megaplot(
  df_veg_time,
  max_breakpoints = 2,
  out_path = "Green_sahara_collapse/Outputs/Time/veg2/mega_plot_time_2bp.png"
)

# Run for 1 breakpoint, create megaplot
run_time_megaplot(
  df_veg_time,
  max_breakpoints = 1,
  out_path = "Green_sahara_collapse/Outputs/Time/veg1/mega_plot_time_1bp.png"
)

# Do same thing for full area plot for SI
# Make one for up to 1 bp and one for up to 2 bp
plot_segmented_full_area_clean <- function(x, y, model_result,
                                           x_lab = "Time (kyr BP)",
                                           y_lab = "Vegetation Cover",
                                           save_path = NULL,
                                           x_limits = NULL,
                                           y_limits = NULL) {
  
  data <- data.frame(x = x, y = y)
  best_model <- model_result$best_model
  
  # Predictions
  data$y_pred <- if (inherits(best_model, "segmented")) {
    predict(best_model)
  } else {
    predict(best_model, newdata = data)
  }
  
  p <- ggplot(data, aes(x = x, y = y_pred)) +
    geom_line(color = "black", size = 1) +
    theme_minimal(base_size = 20) +
    labs(
      x = x_lab,
      y = y_lab
    ) +
    scale_x_reverse()
  
  if (!is.null(x_limits) || !is.null(y_limits)) {
    p <- p + coord_cartesian(xlim = x_limits, ylim = y_limits)
  }
  
  print(p)
  
  if (!is.null(save_path)) {
    ggsave(save_path, plot = p, width = 6, height = 5)
  }
}

# Make full area dataset in kyr BP
df_veg_time_full_area <- df_veg_time_full_area %>%
  mutate(time_kbp = time_bp / 1000)

x_limits_kbp <- range(df_veg_time_full_area$time_kbp, na.rm = TRUE)

# Full area (2 bp) final plot for SI
result_full_area_veg_time_2bp <- fit_best_segmented_model(
  df_veg_time_full_area$time_kbp,
  df_veg_time_full_area$mean_veg_cover,
  max_breakpoints = 2,
  criterion = "BIC"
)

plot_segmented_full_area_clean(
  df_veg_time_full_area$time_kbp,
  df_veg_time_full_area$mean_veg_cover,
  result_full_area_veg_time_2bp,
  save_path = "Green_sahara_collapse/Outputs/Time/veg2/veg_time_full_area_2bp_clean.png",
  x_lab = "Time (kyr BP)",
  y_lab = "Mean Vegetation Cover",
  x_limits = x_limits_kbp,
  y_limits = y_limits_veg_time
)

# Full area (1 bp) final plot for SI
result_full_area_veg_time_1bp <- fit_best_segmented_model(
  df_veg_time_full_area$time_kbp,
  df_veg_time_full_area$mean_veg_cover,
  max_breakpoints = 1,
  criterion = "BIC"
)

plot_segmented_full_area_clean(
  df_veg_time_full_area$time_kbp,
  df_veg_time_full_area$mean_veg_cover,
  result_full_area_veg_time_1bp,
  save_path = "Green_sahara_collapse/Outputs/Time/veg1/veg_time_full_area_1bp_clean.png",
  x_lab = "Time (kyr BP)",
  y_lab = "Mean Vegetation Cover",
  x_limits = x_limits_kbp,
  y_limits = y_limits_veg_time
)

##################################################################################
##################################################################################
# Per-unit-stress breakpoints
# Vegetation cover by Insolation Seasonal Cycle Index

# List of only land grid cells
land_grid_cells <- c(4, 5, 6, 7, 10, 11, 12, 13, 14, 17, 18, 19,
                     20, 21, 23, 24, 25, 26, 27, 28, 30,
                     31, 32, 33, 34, 35)

# Filter df to only include land grid cells
df_veg_seasonal_cycle_index <- df %>%
  filter(grid_id %in% land_grid_cells) %>%
  filter(!is.na(veg_cover)) %>%
  arrange(time_bp)

# Group by time step
# to get full area mean of veg cover and insolation seasonal cycle index at every time step
df_veg_seasonal_cycle_index_full_area <- df_veg_seasonal_cycle_index %>%
  group_by(time_bp) %>%
  summarise(
    mean_veg_cover = mean(veg_cover, na.rm = TRUE),
    mean_seasonal_cycle_index = mean(seasonal_cycle_index, na.rm = TRUE)
  ) %>%
  arrange(time_bp)

y_limits_veg_seasonal_cycle_index <- range(df_veg_seasonal_cycle_index$veg_cover, na.rm=TRUE)
x_limits_veg_seasonal_cycle_index <- range(df_veg_seasonal_cycle_index$seasonal_cycle_index, na.rm=TRUE)

# Full area 2 breakpoints
result_full_area_veg_seasonal_cycle_index_2bp <- fit_best_segmented_model(df_veg_seasonal_cycle_index_full_area$mean_seasonal_cycle_index, 
                                                                df_veg_seasonal_cycle_index_full_area$mean_veg_cover, max_breakpoints=2, criterion="BIC")
plot_segmented_gg_stress(
  df_veg_seasonal_cycle_index_full_area$mean_seasonal_cycle_index, df_veg_seasonal_cycle_index_full_area$mean_veg_cover, 
  result_full_area_veg_seasonal_cycle_index_2bp,
  save_path="Green_sahara_collapse/Outputs/Stress/vi2/veg_by_seasonal_cycle_index_2bp_full_area.png",
  x_lab="Mean Insolation Seasonal Cycle Index", y_lab="Mean Vegetation Cover",
  x_limits = x_limits_veg_seasonal_cycle_index, y_limits = y_limits_veg_seasonal_cycle_index
)
write.csv(
  if(length(result_full_area_veg_seasonal_cycle_index_2bp$breakpoints)==0) data.frame(n_breakpoints=0, time_bp=NA_real_) else
    data.frame(n_breakpoints=length(result_full_area_veg_seasonal_cycle_index_2bp$breakpoints), time_bp=result_full_area_veg_seasonal_cycle_index_2bp$breakpoints),
  file="Green_sahara_collapse/Outputs/Stress/vi2/veg_by_seasonal_cycle_index_2bp_full_area_summary.csv",
  row.names=FALSE
)

# Individual grid cells 2 breakpoints
process_veg_seasonal_cycle_index_grid <- function(grid_data, grid_id) {
  clean_data <- grid_data %>% arrange(time_bp)
  if(nrow(clean_data) < 2) return(NULL)
  
  result <- fit_best_segmented_model(clean_data$seasonal_cycle_index, clean_data$veg_cover, max_breakpoints=2, criterion="BIC")
  
  bp_summary <- if(length(result$breakpoints) == 0) {
    data.frame(grid_id=grid_id, n_breakpoints=0, time_bp=NA_real_)
  } else {
    data.frame(grid_id=grid_id, n_breakpoints=length(result$breakpoints), time_bp=result$breakpoints)
  }
  
  plot_segmented_gg_stress(clean_data$seasonal_cycle_index, clean_data$veg_cover, result,
                           save_path=paste0("Green_sahara_collapse/Outputs/Stress/vi2/", grid_id, "_veg_by_seasonal_cycle_index_2bp.png"),
                           x_lab="Insolation Seasonal Cycle Index", y_lab="Vegetation Cover",
                           y_limits=y_limits_veg_seasonal_cycle_index, x_limits=x_limits_veg_seasonal_cycle_index,
                           plot_title=paste("Grid", grid_id, "- 2 Breakpoints"))
  return(bp_summary)
}

veg_seasonal_cycle_index_grid_list <- split(df_veg_seasonal_cycle_index, df_veg_seasonal_cycle_index$grid_id)
all_grids_veg_seasonal_cycle_index_2bp <- future_lapply(names(veg_seasonal_cycle_index_grid_list), function(gid) process_veg_seasonal_cycle_index_grid(veg_seasonal_cycle_index_grid_list[[gid]], gid))
all_grids_veg_seasonal_cycle_index_2bp_df <- do.call(rbind, all_grids_veg_seasonal_cycle_index_2bp)
write.csv(all_grids_veg_seasonal_cycle_index_2bp_df, file="Green_sahara_collapse/Outputs/Stress/vi2/all_grids_veg_by_seasonal_cycle_index_2bp_summary.csv", row.names=FALSE)

# Full area 1 breakpoint
result_veg_seasonal_cycle_index_1bp <- fit_best_segmented_model(df_veg_seasonal_cycle_index_full_area$mean_seasonal_cycle_index, df_veg_seasonal_cycle_index_full_area$mean_veg_cover, max_breakpoints=1, criterion="BIC")
plot_segmented_gg_stress(
  df_veg_seasonal_cycle_index_full_area$mean_seasonal_cycle_index, df_veg_seasonal_cycle_index_full_area$mean_veg_cover, result_veg_seasonal_cycle_index_1bp,
  save_path="Green_sahara_collapse/Outputs/Stress/vi1/veg_by_seasonal_cycle_index_1bp_full_area.png",
  x_lab="Mean Insolation Seasonal Cycle Index", y_lab="Mean Vegetation Cover",
  x_limits = x_limits_veg_seasonal_cycle_index, y_limits = y_limits_veg_seasonal_cycle_index
)
write.csv(
  if(length(result_veg_seasonal_cycle_index_1bp$breakpoints)==0) data.frame(n_breakpoints=0, time_bp=NA_real_) else
    data.frame(n_breakpoints=length(result_veg_seasonal_cycle_index_1bp$breakpoints), time_bp=result_veg_seasonal_cycle_index_1bp$breakpoints),
  file="Green_sahara_collapse/Outputs/Stress/vi1/veg_by_seasonal_cycle_index_1bp_full_area_summary.csv",
  row.names=FALSE
)

# Individual grid cells 1 breakpoint
process_veg_seasonal_cycle_index_grid_1bp <- function(grid_data, grid_id) {
  clean_data <- grid_data %>% arrange(time_bp)
  if(nrow(clean_data) < 2) return(NULL)
  
  result <- fit_best_segmented_model(clean_data$seasonal_cycle_index, clean_data$veg_cover, max_breakpoints=1, criterion="BIC")
  
  bp_summary <- if(length(result$breakpoints) == 0) {
    data.frame(grid_id=grid_id, n_breakpoints=0, time_bp=NA_real_)
  } else {
    data.frame(grid_id=grid_id, n_breakpoints=length(result$breakpoints), time_bp=result$breakpoints)
  }
  
  plot_segmented_gg_stress(clean_data$seasonal_cycle_index, clean_data$veg_cover, result,
                           save_path=paste0("Green_sahara_collapse/Outputs/Stress/vi1/", grid_id, "_veg_by_seasonal_cycle_index_1bp.png"),
                           x_lab="Insolation Seasonal Cycle Index", y_lab="Vegetation Cover",
                           y_limits=y_limits_veg_seasonal_cycle_index, x_limits=x_limits_veg_seasonal_cycle_index,
                           plot_title=paste("Grid", grid_id, "- 1 Breakpoint"))
  return(bp_summary)
}

all_grids_veg_seasonal_cycle_index_1bp <- future_lapply(names(veg_seasonal_cycle_index_grid_list), function(gid) process_veg_seasonal_cycle_index_grid_1bp(veg_seasonal_cycle_index_grid_list[[gid]], gid))
all_grids_veg_seasonal_cycle_index_1bp_df <- do.call(rbind, all_grids_veg_seasonal_cycle_index_1bp)
write.csv(all_grids_veg_seasonal_cycle_index_1bp_df, file="Green_sahara_collapse/Outputs/Stress/vi1/all_grids_veg_by_seasonal_cycle_index_1bp_summary.csv", row.names=FALSE)

##################################################################################
# Per-unit-stress breakpoints
# Vegetation cover by temperature

options(future.globals.maxSize = 2000 * 1024^2)  # 2 GB

# Filter df to only include land grid cells
df_veg_temp <- df %>%
  filter(grid_id %in% land_grid_cells) %>%
  filter(!is.na(veg_cover)) %>%
  arrange(time_bp)

# Group by time step
# to get full area mean of veg cover and temp at every time step
df_veg_temp_full_area <- df_veg_temp %>%
  group_by(time_bp) %>%
  summarise(
    mean_veg_cover = mean(veg_cover, na.rm = TRUE),
    mean_temp = mean(temp, na.rm = TRUE)
  ) %>%
  arrange(time_bp)

y_limits_veg_temp <- range(df_veg_temp$veg_cover, na.rm=TRUE)
x_limits_veg_temp <- range(df_veg_temp$temp, na.rm=TRUE)

# Full area 2 breakpoints
result_veg_temp_2bp <- fit_best_segmented_model(df_veg_temp_full_area$mean_temp, df_veg_temp_full_area$mean_veg_cover, max_breakpoints=2, criterion="BIC")
plot_segmented_gg_stress(
  df_veg_temp_full_area$mean_temp, df_veg_temp_full_area$mean_veg_cover, result_veg_temp_2bp,
  save_path="Green_sahara_collapse/Outputs/Stress/vt2/veg_by_temp_2bp_full_area.png",
  x_lab="Mean Temperature", y_lab="Mean Vegetation Cover",
  x_limits = x_limits_veg_temp, y_limits = y_limits_veg_temp
)
write.csv(
  if(length(result_veg_temp_2bp$breakpoints)==0) data.frame(n_breakpoints=0, time_bp=NA_real_) else
    data.frame(n_breakpoints=length(result_veg_temp_2bp$breakpoints), time_bp=result_veg_temp_2bp$breakpoints),
  file="Green_sahara_collapse/Outputs/Stress/vt2/veg_by_temp_2bp_full_area_summary.csv",
  row.names=FALSE
)

# Individual grid cells 2 breakpoints
process_veg_temp_grid <- function(grid_data, grid_id) {
  clean_data <- grid_data %>% arrange(time_bp)
  if(nrow(clean_data) < 2) return(NULL)
  
  result <- fit_best_segmented_model(clean_data$temp, clean_data$veg_cover, max_breakpoints=2, criterion="BIC")
  
  bp_summary <- if(length(result$breakpoints) == 0) {
    data.frame(grid_id=grid_id, n_breakpoints=0, time_bp=NA_real_)
  } else {
    data.frame(grid_id=grid_id, n_breakpoints=length(result$breakpoints), time_bp=result$breakpoints)
  }
  
  plot_segmented_gg_stress(clean_data$temp, clean_data$veg_cover, result,
                           save_path=paste0("Green_sahara_collapse/Outputs/Stress/vt2/", grid_id, "_veg_by_temp_2bp.png"),
                           x_lab="Temperature", y_lab="Vegetation Cover",
                           y_limits=y_limits_veg_temp, x_limits=x_limits_veg_temp,
                           plot_title=paste("Grid", grid_id, "- 2 Breakpoints"))
  return(bp_summary)
}

veg_temp_grid_list <- split(df_veg_temp, df_veg_temp$grid_id)
all_veg_temp_2bp <- future_lapply(names(veg_temp_grid_list), function(gid) process_veg_temp_grid(veg_temp_grid_list[[gid]], gid))
all_veg_temp_2bp_df <- do.call(rbind, all_veg_temp_2bp)
write.csv(all_veg_temp_2bp_df, file="Green_sahara_collapse/Outputs/Stress/vt2/all_grids_veg_by_temp_2bp_summary.csv", row.names=FALSE)

# Full area 1 breakpoint
result_veg_temp_1bp <- fit_best_segmented_model(df_veg_temp_full_area$mean_temp, df_veg_temp_full_area$mean_veg_cover, max_breakpoints=1, criterion="BIC")
plot_segmented_gg_stress(
  df_veg_temp_full_area$mean_temp, df_veg_temp_full_area$mean_veg_cover, result_veg_temp_1bp,
  save_path="Green_sahara_collapse/Outputs/Stress/vt1/veg_by_temp_1bp_full_area.png",
  x_lab="Mean Temperature", y_lab="Mean Vegetation Cover",
  x_limits = x_limits_veg_temp, y_limits = y_limits_veg_temp
)
write.csv(
  if(length(result_veg_temp_1bp$breakpoints)==0) data.frame(n_breakpoints=0, time_bp=NA_real_) else
    data.frame(n_breakpoints=length(result_veg_temp_1bp$breakpoints), time_bp=result_veg_temp_1bp$breakpoints),
  file="Green_sahara_collapse/Outputs/Stress/vt1/veg_by_temp_1bp_full_area_summary.csv",
  row.names=FALSE
)

# Individual grids 1 breakpoint
process_veg_temp_grid_1bp <- function(grid_data, grid_id) {
  clean_data <- grid_data %>% arrange(time_bp)
  if(nrow(clean_data) < 2) return(NULL)
  
  result <- fit_best_segmented_model(clean_data$temp, clean_data$veg_cover, max_breakpoints=1, criterion="BIC")
  
  bp_summary <- if(length(result$breakpoints) == 0) {
    data.frame(grid_id=grid_id, n_breakpoints=0, time_bp=NA_real_)
  } else {
    data.frame(grid_id=grid_id, n_breakpoints=length(result$breakpoints), time_bp=result$breakpoints)
  }
  
  plot_segmented_gg_stress(clean_data$temp, clean_data$veg_cover, result,
                           save_path=paste0("Green_sahara_collapse/Outputs/Stress/vt1/", grid_id, "_veg_by_temp_1bp.png"),
                           x_lab="Temperature", y_lab="Vegetation Cover",
                           y_limits=y_limits_veg_temp, x_limits=x_limits_veg_temp,
                           plot_title=paste("Grid", grid_id, "- 1 Breakpoint"))
  return(bp_summary)
}

all_veg_temp_1bp <- future_lapply(names(veg_temp_grid_list), function(gid) process_veg_temp_grid_1bp(veg_temp_grid_list[[gid]], gid))
all_veg_temp_1bp_df <- do.call(rbind, all_veg_temp_1bp)
write.csv(all_veg_temp_1bp_df, file="Green_sahara_collapse/Outputs/Stress/vt1/all_grids_veg_by_temp_1bp_summary.csv", row.names=FALSE)

##################################################################################
# Per-unit-stress breakpoints
# Vegetation cover by Precipitation

# Filter df to only include land grid cells
df_veg_precip <- df %>%
  filter(grid_id %in% land_grid_cells) %>%
  filter(!is.na(veg_cover)) %>%
  arrange(time_bp)

# Group by time step
# to get full area mean of veg cover and precip at every time step
df_veg_precip_full_area <- df_veg_precip %>%
  group_by(time_bp) %>%
  summarise(
    mean_veg_cover = mean(veg_cover, na.rm = TRUE),
    mean_precip = mean(precip, na.rm = TRUE)
  ) %>%
  arrange(time_bp)

y_limits_veg_precip <- range(df_veg_precip$veg_cover, na.rm=TRUE)
x_limits_veg_precip <- range(df_veg_precip$precip, na.rm=TRUE)

# Full area 2 breakpoints
result_veg_precip_2bp <- fit_best_segmented_model(df_veg_precip_full_area$mean_precip, df_veg_precip_full_area$mean_veg_cover, max_breakpoints=2, criterion="BIC")
plot_segmented_gg_stress(
  df_veg_precip_full_area$mean_precip, df_veg_precip_full_area$mean_veg_cover, result_veg_precip_2bp,
  save_path="Green_sahara_collapse/Outputs/Stress/vp2/veg_by_precip_2bp_full_area.png",
  x_lab="Mean Precipitation", y_lab="Mean Vegetation Cover",
  x_limits = x_limits_veg_precip, y_limits = y_limits_veg_precip
)
write.csv(
  if(length(result_veg_precip_2bp$breakpoints)==0) data.frame(n_breakpoints=0, time_bp=NA_real_) else
    data.frame(n_breakpoints=length(result_veg_precip_2bp$breakpoints), time_bp=result_veg_precip_2bp$breakpoints),
  file="Green_sahara_collapse/Outputs/Stress/vp2/veg_by_precip_2bp_full_area_summary.csv",
  row.names=FALSE
)

# Individual grid cells 2 breakpoints
process_veg_precip_grid <- function(grid_data, grid_id) {
  clean_data <- grid_data %>% arrange(time_bp)
  if(nrow(clean_data) < 2) return(NULL)
  
  result <- fit_best_segmented_model(clean_data$precip, clean_data$veg_cover, max_breakpoints=2, criterion="BIC")
  
  bp_summary <- if(length(result$breakpoints) == 0) {
    data.frame(grid_id=grid_id, n_breakpoints=0, time_bp=NA_real_)
  } else {
    data.frame(grid_id=grid_id, n_breakpoints=length(result$breakpoints), time_bp=result$breakpoints)
  }
  
  plot_segmented_gg_stress(clean_data$precip, clean_data$veg_cover, result,
                           save_path=paste0("Green_sahara_collapse/Outputs/Stress/vp2/", grid_id, "_veg_by_precip_2bp.png"),
                           x_lab="Precipitation", y_lab="Vegetation Cover",
                           y_limits=y_limits_veg_precip, x_limits=x_limits_veg_precip,
                           plot_title=paste("Grid", grid_id, "- 2 Breakpoints"))
  return(bp_summary)
}

veg_precip_grid_list <- split(df_veg_precip, df_veg_precip$grid_id)
all_veg_precip_2bp <- future_lapply(names(veg_precip_grid_list), function(gid) process_veg_precip_grid(veg_precip_grid_list[[gid]], gid))
all_veg_precip_2bp_df <- do.call(rbind, all_veg_precip_2bp)
write.csv(all_veg_precip_2bp_df, file="Green_sahara_collapse/Outputs/Stress/vp2/all_grids_veg_by_precip_2bp_summary.csv", row.names=FALSE)

# Full area 1 breakpoint
result_veg_precip_1bp <- fit_best_segmented_model(df_veg_precip_full_area$mean_precip, df_veg_precip_full_area$mean_veg_cover, max_breakpoints=1, criterion="BIC")
plot_segmented_gg_stress(
  df_veg_precip_full_area$mean_precip, df_veg_precip_full_area$mean_veg_cover, result_veg_precip_1bp,
  save_path="Green_sahara_collapse/Outputs/Stress/vp1/veg_by_precip_1bp_full_area.png",
  x_lab="Mean Precipitation", y_lab="Mean Vegetation Cover",
  x_limits = x_limits_veg_precip, y_limits = y_limits_veg_precip
)
write.csv(
  if(length(result_veg_precip_1bp$breakpoints)==0) data.frame(n_breakpoints=0, time_bp=NA_real_) else
    data.frame(n_breakpoints=length(result_veg_precip_1bp$breakpoints), time_bp=result_veg_precip_1bp$breakpoints),
  file="Green_sahara_collapse/Outputs/Stress/vp1/veg_by_precip_1bp_full_area_summary.csv",
  row.names=FALSE
)

# Individual grids 1 breakpoint
process_veg_precip_grid_1bp <- function(grid_data, grid_id) {
  clean_data <- grid_data %>% arrange(time_bp)
  if(nrow(clean_data) < 2) return(NULL)
  
  result <- fit_best_segmented_model(clean_data$precip, clean_data$veg_cover, max_breakpoints=1, criterion="BIC")
  
  bp_summary <- if(length(result$breakpoints) == 0) {
    data.frame(grid_id=grid_id, n_breakpoints=0, time_bp=NA_real_)
  } else {
    data.frame(grid_id=grid_id, n_breakpoints=length(result$breakpoints), time_bp=result$breakpoints)
  }
  
  plot_segmented_gg_stress(clean_data$precip, clean_data$veg_cover, result,
                           save_path=paste0("Green_sahara_collapse/Outputs/Stress/vp1/", grid_id, "_veg_by_precip_1bp.png"),
                           x_lab="Precipitation", y_lab="Vegetation Cover",
                           y_limits=y_limits_veg_precip, x_limits=x_limits_veg_precip,
                           plot_title=paste("Grid", grid_id, "- 1 Breakpoint"))
  return(bp_summary)
}

all_veg_precip_1bp <- future_lapply(names(veg_precip_grid_list), function(gid) process_veg_precip_grid_1bp(veg_precip_grid_list[[gid]], gid))
all_veg_precip_1bp_df <- do.call(rbind, all_veg_precip_1bp)
write.csv(all_veg_precip_1bp_df, file="Green_sahara_collapse/Outputs/Stress/vp1/all_grids_veg_by_precip_1bp_summary.csv", row.names=FALSE)


plan(sequential)

##############################################
# Clean per-unit-stress full area plot for SI
plot_segmented_full_area_clean_stress <- function(x, y, model_result,
                                                  x_lab = "x",
                                                  y_lab = "Vegetation Cover",
                                                  save_path = NULL,
                                                  x_limits = NULL,
                                                  y_limits = NULL) {
  
  data <- data.frame(x = x, y = y)
  best_model <- model_result$best_model
  
  data$y_pred <- if (inherits(best_model, "segmented")) {
    predict(best_model)
  } else {
    predict(best_model, newdata = data)
  }
  
  p <- ggplot(data, aes(x = x, y = y_pred)) +
    geom_line(color = "black", size = 1) +
    theme_minimal(base_size = 15) +
    labs(x = x_lab, y = y_lab)
  
  if (!is.null(x_limits) || !is.null(y_limits)) {
    p <- p + coord_cartesian(xlim = x_limits, ylim = y_limits)
  }
  
  print(p)
  
  if (!is.null(save_path)) {
    ggsave(save_path, p, width = 6, height = 5)
  }
}

# Create per-unit-stress combined "megaplots" with 26 panels for SI
run_stress_megaplot <- function(df, x_var, x_lab, out_path, max_breakpoints = 2) {
  
  df_small <- df[, c("grid_id", x_var, "veg_cover")]
  grid_list <- split(df_small, df_small$grid_id)
  
  plan(multisession, workers = 3)
  
  results <- future_lapply(names(grid_list), function(gid) {
    
    d <- grid_list[[gid]]
    if (nrow(d) < 2) return(NULL)
    
    result <- fit_best_segmented_model(
      d[[x_var]],
      d$veg_cover,
      max_breakpoints = max_breakpoints,
      criterion = "BIC"
    )
    
    x_seq <- sort(unique(d[[x_var]]))
    
    y_pred <- predict(result$best_model,
                      newdata = data.frame(x = x_seq))
    
    data.frame(
      grid_id = as.numeric(gid),
      x = x_seq,
      y = y_pred
    )
  })
  
  plan(sequential)
  
  results <- Filter(Negate(is.null), results)
  plot_data <- bind_rows(results)
  
  # join coordinates
  plot_data <- plot_data %>% left_join(grid_coords, by = "grid_id")
  
  plot_data$lat <- factor(plot_data$lat,
                          levels = rev(sort(unique(plot_data$lat))))
  
  p <- ggplot(plot_data, aes(x = x, y = y)) +
    geom_line(color = "black", size = 0.5) +
    {
      if (x_var == "precip")
        scale_x_continuous(
          labels = scales::label_number(accuracy = 1)
        )
    } +
    facet_grid(lat ~ lon) +
    theme_minimal(base_size = 20) +
    theme(
      strip.text = element_blank(),
      axis.title = element_text(size = 22),
      axis.text = element_text(
        size = 20,
        angle = 45,
        hjust = 1
      )
    ) +
    labs(x = x_lab, y = "Vegetation Cover")
  
  ggsave(out_path, p, width = 12, height = 10)
  
  write.csv(
    plot_data,
    paste0(out_path, "_plot_data.csv"),
    row.names = FALSE
  )
}

# Master wrapper function to run both
run_stress_analysis <- function(df, x_var, x_label, prefix, max_breakpoints) {
  
  # full area
  df_full <- df %>%
    group_by(time_bp) %>%
    summarise(
      x = mean(.data[[x_var]], na.rm = TRUE),
      y = mean(veg_cover, na.rm = TRUE)
    )
  
  result_full <- fit_best_segmented_model(
    df_full$x,
    df_full$y,
    max_breakpoints = max_breakpoints,
    criterion = "BIC"
  )
  
  # clean full-area plot
  plot_segmented_full_area_clean_stress(
    df_full$x,
    df_full$y,
    result_full,
    x_lab = x_label,
    save_path = paste0("Green_sahara_collapse/Outputs/Stress/", prefix,
                       "/full_area_", max_breakpoints, "bp_clean.png")
  )
  
  # megaplot
  run_stress_megaplot(
    df,
    x_var = x_var,
    x_lab = x_label,
    out_path = paste0("Green_sahara_collapse/Outputs/Stress/", prefix,
                      "/mega_plot_", max_breakpoints, "bp.png"),
    max_breakpoints = max_breakpoints
  )
}

# seasonal_cycle_index 1bp and 2bp
run_stress_analysis(df_veg_seasonal_cycle_index, "seasonal_cycle_index",
                    "Insolation Seasonal Cycle Index (Watts/m²)", "vi2", 2)

run_stress_analysis(df_veg_seasonal_cycle_index, "seasonal_cycle_index",
                    "Insolation Seasonal Cycle Index (Watts/m²)", "vi1", 1)

# Temperature 1bp and 2bp
run_stress_analysis(df_veg_temp, "temp",
                    "Temperature (°C)", "vt2", 2)

run_stress_analysis(df_veg_temp, "temp",
                    "Temperature (°C)", "vt1", 1)

options(future.globals.maxSize = 4 * 1024^3)
# Precipitation 1bp and 2bp
run_stress_analysis(df_veg_precip, "precip",
                    "Precipitation (mm/day)", "vp2", 2)

run_stress_analysis(df_veg_precip, "precip",
                    "Precipitation (mm/day)", "vp1", 1)

#########################
#### Optional create full area plots with the raw data below segemented bp models
# Optional full-area stress plot with mean raw data
plot_full_area_stress_with_raw <- function(df, x_var, y_var,
                                           x_lab, y_lab = "Mean Vegetation Cover",
                                           model_result,
                                           save_path = NULL,
                                           y_limits = NULL,
                                           x_limits = NULL) {
  
  # Extract the existing mean data
  df_full <- df %>%
    dplyr::select(
      x = all_of(x_var),
      y = all_of(y_var)
    ) %>%
    dplyr::filter(!is.na(x), !is.na(y)) %>%
    dplyr::arrange(x)
  
  # Extract fitted model
  best_model <- model_result$best_model
  
  # Generate smooth prediction line
  prediction_data <- data.frame(
    x = seq(
      min(df_full$x, na.rm = TRUE),
      max(df_full$x, na.rm = TRUE),
      length.out = 500
    )
  )
  
  prediction_data$y_pred <- predict(
    best_model,
    newdata = prediction_data
  )
  
  # Build plot
  p <- ggplot() +
    
    # Mean raw data
    geom_point(
      data = df_full,
      aes(x = x, y = y),
      color = "grey60",
      alpha = 0.3,
      size = 1
    ) +
    
    # Segmented model
    geom_line(
      data = prediction_data,
      aes(x = x, y = y_pred),
      color = "black",
      linewidth = 1.2
    ) +
    
    theme_minimal(base_size = 15) +
    labs(
      x = x_lab,
      y = y_lab
    )
  
  # Apply axis limits if provided
  if (!is.null(x_limits) || !is.null(y_limits)) {
    p <- p + coord_cartesian(
      xlim = x_limits,
      ylim = y_limits
    )
  }
  
  print(p)
  
  # Save plot
  if (!is.null(save_path)) {
    save_dir <- dirname(save_path)
    
    if (!dir.exists(save_dir)) {
      dir.create(save_dir, recursive = TRUE)
    }
    
    ggsave(save_path, p, width = 6, height = 5)
  }
  
  return(p)
}

# seasonal_cycle_index
plot_full_area_stress_with_raw(
  df = df_veg_seasonal_cycle_index_full_area,
  x_var = "mean_seasonal_cycle_index",
  y_var = "mean_veg_cover",
  x_lab = "Insolation Seasonal Cycle Index (Watts/m²)",
  y_lab = "Mean Vegetation Cover",
  model_result = result_full_area_veg_seasonal_cycle_index_2bp,
  save_path = "Green_sahara_collapse/Outputs/Stress/vi2/full_area_2bp_raw.png"
)

plot_full_area_stress_with_raw(
  df = df_veg_seasonal_cycle_index_full_area,
  x_var = "mean_seasonal_cycle_index",
  y_var = "mean_veg_cover",
  x_lab = "Insolation Seasonal Cycle Index (Watts/m²)",
  y_lab = "Mean Vegetation Cover",
  model_result = result_veg_seasonal_cycle_index_1bp,
  save_path = "Green_sahara_collapse/Outputs/Stress/vi1/full_area_1bp_raw.png"
)

# Temperature
plot_full_area_stress_with_raw(
  df = df_veg_temp_full_area,
  x_var = "mean_temp",
  y_var = "mean_veg_cover",
  x_lab = "Temperature (°C)",
  y_lab = "Mean Vegetation Cover",
  model_result = result_veg_temp_2bp,
  save_path = "Green_sahara_collapse/Outputs/Stress/vt2/full_area_2bp_raw.png"
)

plot_full_area_stress_with_raw(
  df = df_veg_temp_full_area,
  x_var = "mean_temp",
  y_var = "mean_veg_cover",
  x_lab = "Temperature (°C)",
  y_lab = "Mean Vegetation Cover",
  model_result = result_veg_temp_1bp,
  save_path = "Green_sahara_collapse/Outputs/Stress/vt1/full_area_1bp_raw.png"
)

# Precipitation
plot_full_area_stress_with_raw(
  df = df_veg_precip_full_area,
  x_var = "mean_precip",
  y_var = "mean_veg_cover",
  x_lab = "Precipitation (mm/day)",
  y_lab = "Mean Vegetation Cover",
  model_result = result_veg_precip_2bp,
  save_path = "Green_sahara_collapse/Outputs/Stress/vp2/full_area_2bp_raw.png"
)

plot_full_area_stress_with_raw(
  df = df_veg_precip_full_area,
  x_var = "mean_precip",
  y_var = "mean_veg_cover",
  x_lab = "Precipitation (mm/day)",
  y_lab = "Mean Vegetation Cover",
  model_result = result_veg_precip_1bp,
  save_path = "Green_sahara_collapse/Outputs/Stress/vp1/full_area_1bp_raw.png"
)

################################################################################
################################################################################
# Calculate hysteresis loop areas
# Read in full forward data file
df_forward <- read.csv("Green_sahara_collapse/Input data/forward_full_dataset.csv")
tail(df_forward)
head(df_forward)

# Remove spin up period, first 1250 years 
df_forward<-subset(df_forward, time_bp<8750)
head(df_forward)

# Fix units
df_forward$temp <- df_forward$temp - 273.15

df_forward$precip <- df_forward$precip * 86400

# Check
head(df_forward)
summary(df_forward$veg_cover)
# Min and max 0-1

# Read in reverse file
df_reverse <- read.csv("Green_sahara_collapse/Input data/reverse_full_dataset.csv")
head(df_reverse)

# Fix units
df_reverse$temp <- df_reverse$temp - 273.15

df_reverse$precip <- df_reverse$precip * 86400

# Remove spin up period to match forward
df_reverse<-subset(df_reverse, time_bp<8750)

# Check
head(df_reverse)
summary(df_reverse$veg_cover)
# Min and max 0-1

grid_coords <- df_forward %>%
  dplyr::select(grid_id, lat, lon) %>%
  dplyr::distinct()

options(future.globals.maxSize = 4 * 1024^3)  # 4 GB

# Functions
# Breakpoint function
fit_best_segmented_model <- function(x, y, max_breakpoints = 2, criterion = c("BIC", "AIC")) {
  criterion <- match.arg(criterion)
  data <- data.frame(x = x, y = y)
  
  results <- list()
  crit_vals <- c()
  
  fit0 <- lm(y ~ x, data = data)
  results[[1]] <- fit0
  crit_vals[1] <- if (criterion == "BIC") BIC(fit0) else AIC(fit0)
  
  for (n_break in 1:max_breakpoints) {
    tryCatch({
      fit_init <- lm(y ~ x, data = data)
      fit_seg <- segmented(fit_init, seg.Z = ~x, npsi = n_break, control = seg.control(display = FALSE))
      results[[n_break + 1]] <- fit_seg
      crit_vals[n_break + 1] <- if (criterion == "BIC") BIC(fit_seg) else AIC(fit_seg)
    }, error = function(e) {
      results[[n_break + 1]] <- NULL
      crit_vals[n_break + 1] <- Inf
    })
  }
  
  best_index <- which.min(crit_vals)
  best_model <- results[[best_index]]
  
  breakpoints <- if (inherits(best_model, "segmented")) {
    as.numeric(best_model$psi[, "Est."])
  } else {
    numeric(0)
  }
  
  return(list(
    best_model = best_model,
    best_index = best_index - 1,
    all_models = results,
    criterion_values = crit_vals,
    breakpoints = breakpoints
  ))
}

# Fit and predict segmented models function
fit_and_predict <- function(data, x_var) {
  
  result <- fit_best_segmented_model(
    data[[x_var]],
    data$veg_cover,
    max_breakpoints = 2,
    criterion = "BIC"
  )
  
  x_seq <- sort(unique(data[[x_var]]))
  pred_df <- data.frame(x = x_seq)
  
  pred_df$y_pred <- predict(result$best_model, newdata = pred_df)
  names(pred_df) <- c(x_var, "y_pred")
  
  return(pred_df)
}

# Master function for hysteresis analysis:
run_hysteresis_analysis <- function(
    df_forward,
    df_reverse,
    x_var,
    x_lab,
    out_prefix
) {
  
  # Setup
  x_limits <- range(df_forward[[x_var]], na.rm = TRUE)
  y_limits <- range(df_forward$veg_cover, na.rm = TRUE)
  
  grid_ids <- intersect(unique(df_forward$grid_id),
                        unique(df_reverse$grid_id))
  
  outdir <- paste0("Green_sahara_collapse/Outputs/Hysteresis loops/", out_prefix)
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  
  # Grid-level processing
  # Split data before parallel processing 
  df_forward_small <- df_forward[, c("grid_id", x_var, "veg_cover")]
  df_reverse_small <- df_reverse[, c("grid_id", x_var, "veg_cover")]
  
  grid_list_f <- split(df_forward_small, df_forward_small$grid_id)
  grid_list_r <- split(df_reverse_small, df_reverse_small$grid_id)
  
  plan(multisession, workers = 3)
  
  results <- future_lapply(grid_ids, function(gid) {
    
    gid <- as.character(gid)
    
    fwd <- grid_list_f[[gid]]
    rev <- grid_list_r[[gid]]
    
    if (is.null(fwd) || is.null(rev)) {
      message("Missing grid: ", gid)
      return(NULL)
    }
    
    if (!is.data.frame(fwd) || !is.data.frame(rev)) return(NULL)
    
    # Remove NA rows
    fwd <- fwd %>%
      filter(!is.na(.data[[x_var]]), !is.na(veg_cover))
    
    rev <- rev %>%
      filter(!is.na(.data[[x_var]]), !is.na(veg_cover))
    
    # Skip grids with insufficient data
    if (nrow(fwd) < 2 || nrow(rev) < 2) return(NULL)
    
    # Skip grids with no variation
    if (length(unique(fwd[[x_var]])) < 2 ||
        length(unique(rev[[x_var]])) < 2) return(NULL)
    
    if (length(unique(fwd$veg_cover)) < 2 ||
        length(unique(rev$veg_cover)) < 2) return(NULL)
    
    fwd_pred <- fit_and_predict(fwd, x_var)
    rev_pred <- fit_and_predict(rev, x_var)
    
    common_x <- seq(
      max(min(fwd_pred[[x_var]]), min(rev_pred[[x_var]])),
      min(max(fwd_pred[[x_var]]), max(rev_pred[[x_var]])),
      length.out = 300
    )
    
    fwd_i <- approx(fwd_pred[[x_var]], fwd_pred$y_pred, xout = common_x)
    rev_i <- approx(rev_pred[[x_var]], rev_pred$y_pred, xout = common_x)
    
    area <- trapz(common_x, abs(fwd_i$y - rev_i$y))
    
    df_plot <- data.frame(
      x = rep(common_x, 2),
      y = c(fwd_i$y, rev_i$y),
      run = rep(c("forward", "reverse"), each = length(common_x))
    )
    
    shade_df <- data.frame(
      x = common_x,
      ymin = pmin(fwd_i$y, rev_i$y),
      ymax = pmax(fwd_i$y, rev_i$y)
    )
    
    list(
      grid_id = as.numeric(gid),
      area = area,
      plot = list(df_plot = df_plot, shade_df = shade_df)
    )
  })
  
  plan(sequential)
  
  results <- Filter(Negate(is.null), results)
  
  # Combine results
  area_df <- bind_rows(lapply(results, function(x) {
    data.frame(grid_id = x$grid_id, area = x$area)
  }))
  
  write.csv(area_df,
            file.path(outdir, paste0("hysteresis_area_", out_prefix, ".csv")),
            row.names = FALSE)
  
  # Build combined plot
  plot_data <- bind_rows(lapply(results, function(x) {
    cbind(data.frame(grid_id = x$grid_id), x$plot$df_plot)
  }))
  
  shade_data <- bind_rows(lapply(results, function(x) {
    cbind(data.frame(grid_id = x$grid_id), x$plot$shade_df)
  }))
  
  # Join coordinates
  plot_data <- plot_data %>% left_join(grid_coords, by = "grid_id")
  shade_data <- shade_data %>% left_join(grid_coords, by = "grid_id")
  
  plot_data$lat <- factor(plot_data$lat, levels = rev(sort(unique(plot_data$lat))))
  shade_data$lat <- factor(shade_data$lat, levels = rev(sort(unique(shade_data$lat))))
  
  x_breaks <- seq(x_limits[1], x_limits[2], length.out = 3)
  y_breaks <- seq(y_limits[1], y_limits[2], length.out = 3)
  
  if (x_var == "precip") {
    scale_x <- scale_x_continuous(
      breaks = x_breaks,
      labels = scales::label_number(accuracy = 0.01)
    )
  }
  else if (x_var == "seasonal_cycle_index") {
    scale_x <- scale_x_continuous(
      breaks = x_breaks,
      labels = scales::label_number(accuracy = 1)
    )
  } else if (x_var == "temp") {
    scale_x <- scale_x_continuous(
      breaks = x_breaks,
      labels = scales::label_number(accuracy = 1)
    )
  } else {
    scale_x <- scale_x_continuous(breaks = x_breaks)
  }
  
  scale_y <- scale_y_continuous(
    breaks = y_breaks,
    labels = scales::label_number(accuracy = 0.1)
  )
  
  p <- ggplot() +
    geom_ribbon(data = shade_data,
                aes(x = x, ymin = ymin, ymax = ymax),
                fill = "grey70", alpha = 0.5) +
    
    geom_line(data = plot_data,
              aes(x = x, y = y, color = run),
              size = 0.6) +
    
    scale_color_manual(values = c("forward" = "black", "reverse" = "red")) +
    
    facet_grid(lat ~ lon) +
    
    coord_cartesian(xlim = x_limits, ylim = y_limits) +
    
    scale_x + scale_y +
    
    theme_minimal(base_size = 16) +
    
    theme(
      legend.position = "none",
      strip.text = element_blank(),
      axis.title = element_text(size = 18),
      axis.text.x = element_text(
        size = 16,
        angle = 45,
        hjust = 1
      ),
      axis.text.y = element_text(size = 16)
    )+
    
    labs(x = x_lab, y = "Vegetation Cover")
  
  ggsave(file.path(outdir, paste0("mega_plot_", out_prefix, ".png")),
         p, width = 12, height = 10)
  
  # Full area hysteresis
  df_fwd_mean <- df_forward %>%
    group_by(time_bp) %>%
    summarise(
      x = mean(.data[[x_var]], na.rm = TRUE),
      y = mean(veg_cover, na.rm = TRUE)
    )
  
  df_rev_mean <- df_reverse %>%
    group_by(time_bp) %>%
    summarise(
      x = mean(.data[[x_var]], na.rm = TRUE),
      y = mean(veg_cover, na.rm = TRUE)
    )
  
  fwd_mean <- fit_and_predict(
    df_fwd_mean %>% rename(!!x_var := x, veg_cover = y),
    x_var
  )
  
  rev_mean <- fit_and_predict(
    df_rev_mean %>% rename(!!x_var := x, veg_cover = y),
    x_var
  )
  
  common_x <- seq(
    max(min(fwd_mean[[x_var]]), min(rev_mean[[x_var]])),
    min(max(fwd_mean[[x_var]]), max(rev_mean[[x_var]])),
    length.out = 300
  )
  
  fwd_i <- approx(fwd_mean[[x_var]], fwd_mean$y_pred, xout = common_x)
  rev_i <- approx(rev_mean[[x_var]], rev_mean$y_pred, xout = common_x)
  
  full_area <- trapz(common_x, abs(fwd_i$y - rev_i$y))
  
  full_df <- data.frame(
    x = rep(common_x, 2),
    y = c(fwd_i$y, rev_i$y),
    run = rep(c("forward", "reverse"), each = length(common_x))
  )
  
  shade_full <- data.frame(
    x = common_x,
    ymin = pmin(fwd_i$y, rev_i$y),
    ymax = pmax(fwd_i$y, rev_i$y)
  )
  
  # X-axis formatting for full plot
  if (x_var == "precip") {
    scale_x_full <- scale_x_continuous(
      breaks = x_breaks,
      labels = scales::label_number(accuracy = 0.01)
    )
    
  } else if (x_var == "temp") {
    scale_x_full <- scale_x_continuous(
      labels = scales::label_number(accuracy = 1)
    )
  } else {
    scale_x_full <- scale_x_continuous()
  }
  
  # Plot full area
  p_full <- ggplot() +
    
    geom_ribbon(
      data = shade_full,
      aes(x = x, ymin = ymin, ymax = ymax),
      fill = "grey70",
      alpha = 0.5
    ) +
    
    geom_line(
      data = full_df,
      aes(x = x, y = y, color = run),
      size = 1
    ) +
    
    scale_color_manual(
      values = c("forward" = "black", "reverse" = "red")
    ) +
    
    coord_cartesian(xlim = x_limits, ylim = y_limits) +
    
    scale_x_full +
    
    theme_minimal(base_size = 16) +
    
    theme(
      legend.position = "none",
      
      axis.title = element_text(size = 18),
      
      axis.text.x = element_text(
        size = 16
      ),
      
      axis.text.y = element_text(size = 16)
    ) +
    
    labs(
      x = x_lab,
      y = "Vegetation Cover"
    )
  
  ggsave(
    file.path(outdir, paste0("full_area_plot_", out_prefix, ".png")),
    p_full,
    width = 6,
    height = 5
  )
  
  write.csv(
    data.frame(area = full_area),
    file.path(outdir, paste0("full_area_hysteresis_", out_prefix, ".csv")),
    row.names = FALSE
  )
  
  write.csv(
    plot_data,
    file.path(outdir, paste0("plot_data_", out_prefix, ".csv")),
    row.names = FALSE
  )
  
  write.csv(
    shade_data,
    file.path(outdir, paste0("shade_data_", out_prefix, ".csv")),
    row.names = FALSE
  )
}

# Run hysteresis analysis for veg cover vs insolation (seasonal cycle index)
run_hysteresis_analysis(
  df_forward,
  df_reverse,
  x_var = "seasonal_cycle_index",
  x_lab = "Insolation Seasonal Cycle Index (Watts/m²)",
  out_prefix = "vi2"
)

# Run hysteresis analysis for veg cover vs temperature
run_hysteresis_analysis(
  df_forward,
  df_reverse,
  x_var = "temp",
  x_lab = "Temperature (C)",
  out_prefix = "vt2"
)

# Run hysteresis analysis for veg cover vs precipitation 
run_hysteresis_analysis(
  df_forward,
  df_reverse,
  x_var = "precip",
  x_lab = "Precipitation (mm/day)",
  out_prefix = "vp2"
)

###############################################################################
###############################################################################
###############################################################################
# Multivariate spatial autocorrelation analysis

# Create combined data set of all breakpoint (per unit time and stress) 
#and hysteresis variables from above

# Load coordinate data
df_coords <- read.csv("Green_sahara_collapse/Input data/forward_full_dataset.csv") %>%
  dplyr::select(grid_id, lat, lon) %>%
  distinct(grid_id, .keep_all = TRUE)   

# Load vegetation cover per unit time breakpoint variables
# Rename breakpoint variable names and compute transition speed (time between bp2 and 1)

time_veg_1bp <- read.csv("Green_sahara_collapse/Outputs/Time/veg1/all_grids_veg_by_time_1bp_summary.csv") %>%
  rename(time_1bp_bp1 = time_bp) %>%
  dplyr::select(grid_id, time_1bp_bp1) %>%
  distinct(grid_id, .keep_all = TRUE)

time_veg_2bp <- read.csv("Green_sahara_collapse/Outputs/Time/veg2/all_grids_veg_by_time_2bp_summary.csv") %>%
  group_by(grid_id) %>%
  arrange(desc(time_bp), .by_group = TRUE) %>%
  mutate(breakpoint = paste0("bp", row_number())) %>%
  pivot_wider(names_from = breakpoint, values_from = time_bp) %>%
  mutate(
    transition_speed = ifelse(
      !is.na(bp1) & !is.na(bp2),
      bp1 - bp2,
      NA_real_
    )
  ) %>%
  ungroup() %>%
  rename(
    time_2bp_bp1 = bp1,
    time_2bp_bp2 = bp2,
    time_transition_speed = transition_speed
  ) %>%
  dplyr::select(
    grid_id,
    time_2bp_bp1,
    time_2bp_bp2,
    time_transition_speed
  ) %>%
  
  distinct(grid_id, .keep_all = TRUE)

# Load vegetation cover per unit time breakpoint variables
# Vegetation cover by insolation seasonal cycle index
stress_veg_seasonal_cycle_index_1bp <- read.csv("Green_sahara_collapse/Outputs/Stress/vi1/all_grids_veg_by_seasonal_cycle_index_1bp_summary.csv") %>%
  rename(stress_vi_1bp_bp1 = time_bp) %>%
  dplyr::select(grid_id, stress_vi_1bp_bp1) %>%
  distinct(grid_id, .keep_all = TRUE)

stress_veg_seasonal_cycle_index_2bp <- read.csv("Green_sahara_collapse/Outputs/Stress/vi2/all_grids_veg_by_seasonal_cycle_index_2bp_summary.csv") %>%
  group_by(grid_id) %>%
  arrange(desc(time_bp), .by_group = TRUE) %>%
  mutate(breakpoint = paste0("bp", row_number())) %>%     # label dynamically
  pivot_wider(names_from = breakpoint, values_from = time_bp) %>%
  mutate(
    transition_speed = ifelse(!is.na(bp1) & !is.na(bp2), bp1 - bp2, NA_real_)
  ) %>%
  ungroup() %>%
  rename(
    stress_vi_2bp_bp1 = bp1,
    stress_vi_2bp_bp2 = bp2,
    stress_vi_transition_speed = transition_speed
  ) %>%
  dplyr::select(grid_id, stress_vi_2bp_bp1, stress_vi_2bp_bp2, stress_vi_transition_speed) %>%
  distinct(grid_id, .keep_all = TRUE)

# Vegetation cover by precip
stress_veg_precip_1bp<- read.csv("Green_sahara_collapse/Outputs/Stress/vp1/all_grids_veg_by_precip_1bp_summary.csv")%>%
  rename(stress_vp_1bp_bp1 = time_bp) %>%
  dplyr::select(grid_id, stress_vp_1bp_bp1) %>%
  distinct(grid_id, .keep_all = TRUE)

stress_veg_precip_2bp <- read.csv("Green_sahara_collapse/Outputs/Stress/vp2/all_grids_veg_by_precip_2bp_summary.csv") %>%
  group_by(grid_id) %>%
  arrange(desc(time_bp), .by_group = TRUE) %>%
  mutate(breakpoint = paste0("bp", row_number())) %>%     # label dynamically
  pivot_wider(names_from = breakpoint, values_from = time_bp) %>%
  mutate(
    transition_speed = ifelse(!is.na(bp1) & !is.na(bp2), bp1 - bp2, NA_real_)
  ) %>%
  ungroup() %>%
  rename(
    stress_vp_2bp_bp1 = bp1,
    stress_vp_2bp_bp2 = bp2,
    stress_vp_transition_speed = transition_speed
  ) %>%
  dplyr::select(grid_id, stress_vp_2bp_bp1, stress_vp_2bp_bp2, stress_vp_transition_speed) %>%
  distinct(grid_id, .keep_all = TRUE)

# Vegetation cover by temp
stress_veg_temp_1bp<- read.csv("Green_sahara_collapse/Outputs/Stress/vt1/all_grids_veg_by_temp_1bp_summary.csv")%>%
  rename(stress_vt_1bp_bp1 = time_bp) %>%
  dplyr::select(grid_id, stress_vt_1bp_bp1) %>%
  distinct(grid_id, .keep_all = TRUE)

stress_veg_temp_2bp <- read.csv("Green_sahara_collapse/Outputs/Stress/vt2/all_grids_veg_by_temp_2bp_summary.csv") %>%
  group_by(grid_id) %>%
  arrange(desc(time_bp), .by_group = TRUE) %>%
  mutate(breakpoint = paste0("bp", row_number())) %>%     # dynamically label
  pivot_wider(names_from = breakpoint, values_from = time_bp) %>%
  mutate(
    transition_speed = ifelse(!is.na(bp1) & !is.na(bp2), bp1 - bp2, NA_real_)
  ) %>%
  ungroup() %>%
  rename(
    stress_vt_2bp_bp1 = bp1,
    stress_vt_2bp_bp2 = bp2,
    stress_vt_transition_speed = transition_speed
  ) %>%
  dplyr::select(grid_id, stress_vt_2bp_bp1, stress_vt_2bp_bp2, stress_vt_transition_speed) %>%
  distinct(grid_id, .keep_all = TRUE)

# Load hysteresis loop area variables
areas_veg_seasonal_cycle_index <- read.csv("Green_sahara_collapse/Outputs/Hysteresis loops/vi2/hysteresis_area_vi2.csv") %>%
  filter(grid_id %in% c(4, 5, 6, 7, 10, 11, 12, 13, 14, 
                        17, 18, 19, 20, 21, 23, 24, 25, 
                        26, 27, 28, 30, 31, 32, 33, 34, 35)) %>%
  rename(area_veg_seasonal_cycle_index = area) %>%
  dplyr::select(grid_id, area_veg_seasonal_cycle_index) %>%
  distinct(grid_id, .keep_all = TRUE)

areas_veg_precip <- read.csv("Green_sahara_collapse/Outputs/Hysteresis loops/vp2/hysteresis_area_vp2.csv")%>%
  rename(area_veg_precip = area)%>%
  dplyr::select(grid_id, area_veg_precip) %>%
  distinct(grid_id, .keep_all = TRUE)

areas_veg_temp <- read.csv("Green_sahara_collapse/Outputs/Hysteresis loops/vt2/hysteresis_area_vt2.csv")%>%
  rename(area_veg_temp = area)%>%
  dplyr::select(grid_id, area_veg_temp) %>%
  distinct(grid_id, .keep_all = TRUE)

# Combine all breakpoint and hysteresis variables
veg_all <- df_coords %>%
  left_join(time_veg_1bp, by = "grid_id") %>%
  left_join(time_veg_2bp, by = "grid_id") %>%
  left_join(stress_veg_seasonal_cycle_index_1bp, by = "grid_id") %>%
  left_join(stress_veg_seasonal_cycle_index_2bp, by = "grid_id") %>%
  left_join(stress_veg_precip_1bp, by = "grid_id") %>%
  left_join(stress_veg_precip_2bp, by = "grid_id") %>%
  left_join(stress_veg_temp_1bp, by = "grid_id") %>%
  left_join(stress_veg_temp_2bp, by = "grid_id") %>%
  left_join(areas_veg_precip, by = "grid_id")%>%
  left_join(areas_veg_seasonal_cycle_index, by = "grid_id")%>%
  left_join(areas_veg_temp, by = "grid_id")

# Filter to only include land grid cells
veg_all <- veg_all %>%
  filter(grid_id %in% land_grid_cells)

# Check results
nrow(veg_all)
str(veg_all)

# Establish variables sets
var_sets <- list(
  veg_all = c(
    "time_1bp_bp1","time_2bp_bp1","time_2bp_bp2","time_transition_speed",
    "stress_vi_1bp_bp1","stress_vi_2bp_bp1","stress_vi_2bp_bp2","stress_vi_transition_speed",
    "stress_vp_1bp_bp1","stress_vp_2bp_bp1","stress_vp_2bp_bp2","stress_vp_transition_speed",
    "stress_vt_1bp_bp1","stress_vt_2bp_bp1","stress_vt_2bp_bp2","stress_vt_transition_speed",
    "area_veg_seasonal_cycle_index","area_veg_precip","area_veg_temp"
  ),
  
  veg_time = c(
    "time_1bp_bp1","time_2bp_bp1","time_2bp_bp2","time_transition_speed"
  ),
  
  veg_stress_all = c(
    "stress_vi_1bp_bp1","stress_vi_2bp_bp1","stress_vi_2bp_bp2","stress_vi_transition_speed",
    "stress_vp_1bp_bp1","stress_vp_2bp_bp1","stress_vp_2bp_bp2","stress_vp_transition_speed",
    "stress_vt_1bp_bp1","stress_vt_2bp_bp1","stress_vt_2bp_bp2","stress_vt_transition_speed",
    "area_veg_seasonal_cycle_index","area_veg_precip","area_veg_temp"
  ),
  veg_stress_seasonal_cycle_index = c(
    "stress_vi_1bp_bp1","stress_vi_2bp_bp1","stress_vi_2bp_bp2","stress_vi_transition_speed",
    "area_veg_seasonal_cycle_index"
  ),
  veg_stress_temp = c(
    "stress_vt_1bp_bp1","stress_vt_2bp_bp1","stress_vt_2bp_bp2","stress_vt_transition_speed",
    "area_veg_temp"
  ),
  veg_stress_precip = c(
    "stress_vp_1bp_bp1","stress_vp_2bp_bp1","stress_vp_2bp_bp2","stress_vp_transition_speed",
    "area_veg_precip"
  )
)

# Define function for 3 NA treatments
apply_na_treatment <- function(df, vars, method) {
  
  df_sub <- df %>% dplyr::select(all_of(vars))
  
  if (method == "v1_NA999999") {
    df_sub <- df_sub %>%
      mutate(across(everything(), ~ ifelse(is.na(.), 999999, .)))
  }
  
  if (method == "v2_DropColumns") {
    df_sub <- df_sub[, colSums(is.na(df_sub)) == 0]
  }
  
  if (method == "v3_ReplaceBP2") {
    df <- df %>%
      mutate(
        time_2bp_bp2 = ifelse(is.na(time_2bp_bp2), time_2bp_bp1, time_2bp_bp2),
        stress_vi_2bp_bp2 = ifelse(is.na(stress_vi_2bp_bp2), stress_vi_2bp_bp1, stress_vi_2bp_bp2),
        stress_vp_2bp_bp2 = ifelse(is.na(stress_vp_2bp_bp2), stress_vp_2bp_bp1, stress_vp_2bp_bp2),
        stress_vt_2bp_bp2 = ifelse(is.na(stress_vt_2bp_bp2), stress_vt_2bp_bp1, stress_vt_2bp_bp2),
        
        time_transition_speed = time_1bp_bp1 - time_2bp_bp2,
        stress_vi_transition_speed = stress_vi_1bp_bp1 - stress_vi_2bp_bp2,
        stress_vp_transition_speed = stress_vp_1bp_bp1 - stress_vp_2bp_bp2,
        stress_vt_transition_speed = stress_vt_1bp_bp1 - stress_vt_2bp_bp2
      )
    
    df_sub <- df %>% dplyr::select(all_of(vars))
  }
  
  return(df_sub)
}

# Set random seed for reproducibility
set.seed(123)

# Define function for PCA and multispati (spatial autocrrelation analysis)
run_multispati <- function(df_vars, lw) {
  
  res_pca <- dudi.pca(df_vars, scale = TRUE, scannf = FALSE, nf = 3)
  res_ms  <- multispati(res_pca, lw, scannf = FALSE, nfposi = 2, nfnega = 0)
  
  list(pca = res_pca, ms = res_ms)
}

# Permutation test function
run_perm_test <- function(res_pca, res_ms, lw, data_matrix, version_label, nperm = 999) {
  
  message("Running Moran's I permutation test for ", version_label)
  
  cs_scores <- res_ms$li
  n_axes <- min(2, ncol(cs_scores))
  
  # Observed Moran’s I
  obs_I <- sapply(1:n_axes, function(k)
    spdep::moran(cs_scores[, k], lw,
                 n = nrow(cs_scores),
                 S0 = spdep::Szero(lw))$I
  )
  
  # Permutations
  perm_I <- matrix(NA, nperm, n_axes)
  
  for (i in 1:nperm) {
    perm_idx <- sample(1:nrow(cs_scores))
    
    for (k in 1:n_axes) {
      perm_I[i, k] <- spdep::moran(
        cs_scores[perm_idx, k],
        lw,
        n = nrow(cs_scores),
        S0 = spdep::Szero(lw)
      )$I
    }
  }
  
  # p-values
  p_vals <- sapply(1:n_axes, function(k)
    (sum(perm_I[, k] >= obs_I[k], na.rm = TRUE) + 1) / (nperm + 1)
  )
  
  data.frame(
    version = version_label,
    statistic = paste0("axis", 1:n_axes, "_moranI"),
    observed  = obs_I,
    mean_null = colMeans(perm_I, na.rm = TRUE),
    sd_null   = apply(perm_I, 2, sd, na.rm = TRUE),
    p_value   = p_vals
  )
}

# Plot spatial components function
plot_spatial_components <- function(veg_df, res, version_label, output_folder) {
  
  dir.create(output_folder, recursive = TRUE, showWarnings = FALSE)
  
  spatial_scores <- data.frame(
    grid_id = veg_df$grid_id,
    lon = veg_df$lon,
    lat = veg_df$lat,
    cs1 = res$li[,1],
    cs2 = if (ncol(res$li) >= 2) res$li[,2] else NA_real_
  )
  
  # CS1 plot
  spatial_scores$fill_cs1 <- ifelse(spatial_scores$cs1 >= 0, "black", "white")
  
  p1 <- ggplot(spatial_scores, aes(x = lon, y = lat)) +
    geom_point(
      aes(size = abs(cs1), fill = fill_cs1),
      shape = 22,
      color = "black"
    ) +
    scale_fill_identity() +
    scale_size(range = c(2, 10))+
    coord_fixed() +
    labs(x = "Lon", y = "Lat") +
    theme_minimal() +
    theme(
      legend.position = "none",
      plot.title = element_blank()
    )
  
  ggsave(
    file.path(output_folder, paste0("cs1_map.png")),
    p1,
    width = 7, height = 5, dpi = 300
  )
  
  # CS2 plot
  spatial_scores$fill_cs2 <- ifelse(spatial_scores$cs2 >= 0, "black", "white")
  
  p2 <- ggplot(spatial_scores, aes(x = lon, y = lat)) +
    geom_point(
      aes(size = abs(cs2), fill = fill_cs2),
      shape = 22,
      color = "black"
    ) +
    scale_fill_identity() +
    scale_size(range = c(2, 10)) +
    coord_fixed() +
    labs(x = "Lon", y = "Lat") +
    theme_minimal() +
    theme(
      legend.position = "none",
      plot.title = element_blank()
    )
  
  ggsave(
    file.path(output_folder, paste0("cs2_map.png")),
    p2,
    width = 7, height = 5, dpi = 300
  )
  
  # Save scores
  write.csv(
    spatial_scores,
    file.path(output_folder, paste0("cs_scores_", version_label, ".csv")),
    row.names = FALSE
  )
  
  message("Saved CS maps + scores for: ", version_label)
}

# Master pipeline
# include permutation test 

run_analysis <- function(df_full, var_sets, output_base) {
  
  # Create output folder if it doesn't exist
  dir.create(output_base, recursive = TRUE, showWarnings = FALSE)
  
  results_all <- list()
  all_cs_scores <- list()
  
  for (set_name in names(var_sets)) {
    
    message("Running variable set: ", set_name)
    
    vars <- var_sets[[set_name]]
    
    for (method in c("v1_NA999999","v2_DropColumns","v3_ReplaceBP2")) {
      
      message("  NA method: ", method)
      
      df_vars <- apply_na_treatment(df_full, vars, method)
      
      # Skip if too few variables
      if (ncol(df_vars) < 2) {
        message("  Skipped (not enough variables)")
        next
      }
      
      # Ensure coordinates match rows used
      coords <- as.matrix(df_full %>% dplyr::select(lon, lat))
      nb <- knn2nb(knearneigh(coords, k = 4))
      lw <- nb2listw(nb, style = "W")
      
      res <- run_multispati(df_vars, lw)
      
      # Extract CS scores (first 2 axes, only if two exist)
      n_axes <- min(2, ncol(res$ms$li))
      
      cs_df <- as.data.frame(res$ms$li[, 1:n_axes, drop = FALSE])
      
      # Ensure both cs1 and cs2 always exist
      if (n_axes == 1) {
        colnames(cs_df) <- "cs1"
        cs_df$cs2 <- NA_real_
      } else {
        colnames(cs_df) <- c("cs1", "cs2")
      }
      
      # Attach grid + coords
      cs_df <- bind_cols(
        df_full %>% dplyr::select(grid_id, lon, lat),
        cs_df
      ) %>%
        mutate(
          var_set = set_name,
          na_method = method
        )
      
      # Save individual file
      write.csv(
        cs_df,
        file = file.path(
          output_base,
          paste0("cs_scores_", set_name, "_", method, ".csv")
        ),
        row.names = FALSE
      )
      
      # Permutation test
      perm <- run_perm_test(
        res_pca = res$pca,
        res_ms  = res$ms,
        lw = lw,
        data_matrix = df_vars,
        version_label = paste(set_name, method, sep = "_"),
        nperm = 999
      )
      
      # Save permutation results
      write.csv(
        perm,
        file = file.path(output_base,
                         paste0("perm_", set_name, "_", method, ".csv")),
        row.names = FALSE
      )
      
      # Save spatial plots
      plot_spatial_components(
        veg_df = df_full,
        res = res$ms,
        version_label = paste(set_name, method, sep = "_"),
        output_folder = file.path(output_base, set_name, method)
      )
      
      # Save loadings
      write.csv(
        data.frame(
          variable = rownames(res$ms$c1),
          loading = res$ms$c1[,1]
        ),
        file = file.path(output_base,
                         paste0("loadings_", set_name, "_", method, ".csv")),
        row.names = FALSE
      )
      
      results_all[[paste(set_name, method, sep = "_")]] <- list(
        res = res,
        perm = perm
      )
      
      all_cs_scores[[paste(set_name, method, sep = "_")]] <- cs_df
    }
  }
  
  return(list(results_all,
              cs_scores = all_cs_scores))
}

# Run everything
results <- run_analysis(
  df_full = veg_all,
  var_sets = var_sets,
  output_base = "Green_sahara_collapse/Outputs/Multivariate Morans/"
)

# Combine moran's and permutation results in one csv
files <- list.files(
  "Green_sahara_collapse/Outputs/Multivariate Morans/",
  pattern = "^perm_.*\\.csv$",
  full.names = TRUE
)

# Read all
all_perm <- map_dfr(files, read.csv)

# Convert to wide format
perm_wide <- all_perm %>%
  mutate(axis = gsub("_moranI", "", statistic)) %>%
  dplyr::select(-statistic) %>%
  pivot_wider(
    names_from = axis,
    values_from = c(observed, mean_null, sd_null, p_value),
    names_glue = "{axis}_{.value}"
  )

# Rename columns
perm_wide <- perm_wide %>%
  rename(
    cs1_moranI    = axis1_observed,
    cs2_moranI    = axis2_observed,
    cs1_mean_null = axis1_mean_null,
    cs2_mean_null = axis2_mean_null,
    cs1_sd_null   = axis1_sd_null,
    cs2_sd_null   = axis2_sd_null,
    cs1_p_value   = axis1_p_value,
    cs2_p_value   = axis2_p_value
  )

perm_wide <- perm_wide %>%
  separate(version, into = c("var_set", "na_method"), sep = "_v", extra = "merge") %>%
  mutate(na_method = paste0("v", na_method))

head(perm_wide)

write.csv(
  perm_wide,
  "Green_sahara_collapse/Outputs/Multivariate Morans/combined_morans_and_permutation_results.csv",
  row.names = FALSE
)

perm_wide<-read.csv("Green_sahara_collapse/Outputs/Multivariate Morans/combined_morans_and_permutation_results.csv")
perm_wide

# Write a combined cs score df
combined_cs <- bind_rows(results$cs_scores)
head(combined_cs)

combined_cs_wide <- combined_cs %>%
  mutate(
    name = paste(var_set, na_method, sep = "_")
  ) %>%
  dplyr::select(grid_id, name, cs1, cs2) %>%
  pivot_wider(
    names_from = name,
    values_from = c(cs1, cs2),
    names_glue = "{name}_{.value}"
  )

write.csv(
  combined_cs_wide,
  file = file.path("Green_sahara_collapse/Outputs/combined_cs_scores.csv"),
  row.names = FALSE
)

# New dataset that only includes cs scores where the p-value < 0.05
# Identify significant axes
significant_tests <- perm_wide %>%
  dplyr::select(var_set, na_method, cs1_p_value, cs2_p_value) %>%
  pivot_longer(
    cols = starts_with("cs"),
    names_to = "axis",
    values_to = "p_value"
  ) %>%
  mutate(
    axis = ifelse(grepl("cs1", axis), "cs1", "cs2")
  ) %>%
  filter(p_value < 0.05)
head(significant_tests)

# Make combined_cs into the long format to match significant_tests
combined_cs_long <- combined_cs %>% pivot_longer(
  cols = c(cs1, cs2),
  names_to = "axis",
  values_to = "cs_value")

# Filter to only significant tests
cs_significant <- combined_cs_long %>%
  inner_join(significant_tests, by = c("var_set", "na_method", "axis"))
head(cs_significant)

write.csv(
  cs_significant,
  "Green_sahara_collapse/Outputs/combined_cs_scores_significant_only.csv",
  row.names = FALSE)

# Count of significant versus non significant for cs1 and cs2
significance_summary <- perm_wide %>%
  summarise(
    cs1_sig = sum(cs1_p_value < 0.05, na.rm = TRUE),
    cs2_sig = sum(cs2_p_value < 0.05, na.rm = TRUE),
    total_tests = n()
  )

significance_summary

# Mean moran's I for CS1 vs CS2
perm_wide<-read.csv("Green_sahara_collapse/Outputs/Multivariate Morans/combined_morans_and_permutation_results.csv")
head(perm_wide,n=20)
moransI_means<-perm_wide  %>%
  summarise(mean_morans_cs1 = mean(cs1_moranI, na.rm = TRUE),
            mean_morans_cs2 = mean(cs2_moranI, na.rm = TRUE))
moransI_means

# Mean moran's I ONLY including significant spatial components
cs1_moransI_signif_mean<-perm_wide  %>%
  filter(cs1_p_value<0.05) %>%
  summarise(mean_morans_cs1 = mean(cs1_moranI, na.rm = TRUE),
            min_morans_cs1=min(cs1_moranI, na.rm = TRUE),
            max_morans_cs1=max(cs1_moranI, na.rm = TRUE))
cs1_moransI_signif_mean

cs2_moransI_signif_mean<-perm_wide  %>%
  filter(cs2_p_value<0.05) %>%
  summarise(mean_morans_cs2 = mean(cs2_moranI, na.rm = TRUE),
            min_morans_cs2=min(cs2_moranI, na.rm = TRUE),
            max_morans_cs2=max(cs2_moranI, na.rm = TRUE))
cs2_moransI_signif_mean

cs1_moransI_signif<-perm_wide  %>%
  filter(cs1_p_value<0.05)

cs2_moransI_signif<-perm_wide  %>%
  filter(cs2_p_value<0.05)

##########################################################################
##########################################################################
# Swap the signs (- or +) so that the two groups are aligned 
# Current issue is that the sign of the eigenvector is arbitrary
# So visual comparisons across varaibles sets can be visually inconsistent unless 
# signs are aligned
# Global sign alignment procedure for each CS axis (cs1, cs2) based on maximising
# spatial agreement of the positive/negative groupings across variable sets

# Flip entire variable sets only, never flip individual cells
# Preserve magnitudes exactly
# Only use significant spatial components
# Use a consensus alignment from the veg all subsets
cs_significant<-read.csv("Green_sahara_collapse/Outputs/combined_cs_scores_significant_only.csv")

# Function to align one axis (cs1 or cs2)
align_cs_axis <- function(df_axis) {
  
  df_axis <- df_axis %>%
    mutate(dataset = paste(var_set, na_method, sep = "_"))
  
  # Create grid-cell x dataset matrix
  score_wide <- df_axis %>%
    dplyr::select(grid_id, dataset, cs_value) %>%
    tidyr::pivot_wider(
      names_from = dataset,
      values_from = cs_value
    ) %>%
    arrange(grid_id)
  
  grid_ids <- score_wide$grid_id
  
  score_matrix <- as.matrix(
    score_wide %>% dplyr::select(-grid_id)
  )
  
  storage.mode(score_matrix) <- "numeric"
  
  # Identify the three full-variable reference datasets
  reference_names <- c(
    "veg_all_v1_NA999999",
    "veg_all_v2_DropColumns",
    "veg_all_v3_ReplaceBP2"
  )
  
  if (!all(reference_names %in% colnames(score_matrix))) {
    stop("One or more veg_all reference datasets are missing.")
  }
  
  # Standardise each dataset
  z_matrix <- scale(score_matrix)
  
  # Extract the three reference datasets
  ref_matrix <- z_matrix[, reference_names, drop = FALSE]
  
  # Use the first reference dataset as the initial orientation
  reference_orientation <- ref_matrix[, 1]
  
  # Align the other two reference datasets to it
  reference_flips <- rep(1, 3)
  
  for (j in 2:3) {
    
    r <- cor(
      ref_matrix[, j],
      reference_orientation,
      use = "pairwise.complete.obs"
    )
    
    if (is.finite(r) && r < 0) {
      reference_flips[j] <- -1
    }
  }
  
  ref_aligned <- sweep(
    ref_matrix,
    2,
    reference_flips,
    "*"
  )
  
  # Calculate consensus reference across the three treatments
  consensus_reference <- rowMeans(
    ref_aligned,
    na.rm = TRUE
  )
  
  # Correlate every dataset with the consensus reference
  correlations <- sapply(seq_len(ncol(z_matrix)), function(j) {
    
    cor(
      z_matrix[, j],
      consensus_reference,
      use = "pairwise.complete.obs"
    )
  })
  
  names(correlations) <- colnames(z_matrix)
  
  # Determine which datasets need flipping
  flip_table <- data.frame(
    dataset = names(correlations),
    correlation_with_consensus = correlations,
    flip = correlations < 0
  )
  
  # Apply flips to original, unstandardised scores
  aligned_df <- df_axis %>%
    left_join(flip_table, by = "dataset") %>%
    mutate(
      cs_value_aligned = ifelse(
        flip,
        -cs_value,
        cs_value
      )
    )
  
  return(list(
    aligned_scores = aligned_df,
    flip_table = flip_table,
    consensus_reference = consensus_reference,
    reference_flips = data.frame(
      dataset = reference_names,
      flip = reference_flips == -1
    )
  ))
}

# Run alignment for cs1 and cs2 separately 
cs1_data <- cs_significant %>%
  filter(axis == "cs1")

cs2_data <- cs_significant %>%
  filter(axis == "cs2")

cs1_aligned <- align_cs_axis(cs1_data)
cs2_aligned <- align_cs_axis(cs2_data)

# Combine results
cs_aligned <- bind_rows(
  cs1_aligned$aligned_scores,
  cs2_aligned$aligned_scores
)

# Is there consensus between the three missing treatments on whether to flip?
cs1_aligned$reference_flips
cs2_aligned$reference_flips

# Inspect the correlations of all datasets against the consensus
# If the correlation is close to -1 should flip (ie = TRUE)
cs1_aligned$flip_table
cs2_aligned$flip_table

# Save flip tables
write.csv(
  cs1_aligned$flip_table,
  "Green_sahara_collapse/Outputs/Multivariate Morans/cs1_flip_table.csv",
  row.names = FALSE
)

write.csv(
  cs2_aligned$flip_table,
  "Green_sahara_collapse/Outputs/Multivariate Morans/cs2_flip_table.csv",
  row.names = FALSE
)

# Save aligned scores
write.csv(
  cs_aligned,
  "Green_sahara_collapse/Outputs/Multivariate Morans/cs_scores_significant_aligned.csv",
  row.names = FALSE
)

# Create wide version
cs_aligned_wide <- cs_aligned %>%
  mutate(
    dataset = paste(var_set, na_method, axis, sep = "_")
  ) %>%
  dplyr::select(
    grid_id,
    dataset,
    cs_value_aligned
  ) %>%
  tidyr::pivot_wider(
    names_from = dataset,
    values_from = cs_value_aligned
  )

write.csv(
  cs_aligned_wide,
  "Green_sahara_collapse/Outputs/Multivariate Morans/cs_scores_significant_aligned_wide.csv",
  row.names = FALSE
)

# Replace original cs_value with aligned version
cs_aligned_final <- cs_aligned %>%
  mutate(cs_value = cs_value_aligned) %>%
  dplyr::select(
    grid_id,
    lon,
    lat,
    var_set,
    na_method,
    axis,
    cs_value
  )
tail(cs_aligned_final)

write.csv(
  cs_aligned_final,
  "Green_sahara_collapse/Outputs/Multivariate Morans/cs_scores_significant_aligned_final.csv",
  row.names = FALSE
)

#############################################################################
############################
# Combined plots for SI
# Clean labels
cs_aligned_final<-read.csv("Green_sahara_collapse/Outputs/Multivariate Morans/cs_scores_significant_aligned_final.csv")
cs_plot_data <- cs_aligned_final %>%
  mutate(
    # Pretty labels
    var_set = recode(var_set,
                     "veg_all" = "All variables",
                     "veg_time" = "All per-unit-time",
                     "veg_stress_all" = "All per-unit-stress",
                     "veg_stress_seasonal_cycle_index" = "Stress:\ninsolation SCI",
                     "veg_stress_precip" = "Stress: precipitation",
                     "veg_stress_temp" = "Stress: temperature"
    ),
    
    na_method = recode(na_method,
                       "v1_NA999999" = "NA 999,999",
                       "v2_DropColumns" = "Drop columns",
                       "v3_ReplaceBP2" = "Replace BP2"
    )
  )
# Dictate ordering
cs_plot_data <- cs_plot_data %>%
  mutate(
    var_set = factor(var_set, levels = c(
      "All variables",
      "All per-unit-time",
      "All per-unit-stress",
      "Stress:\ninsolation SCI",
      "Stress: precipitation",
      "Stress: temperature"
    )),
    
    na_method = factor(na_method, levels = c(
      "NA 999,999",
      "Drop columns",
      "Replace BP2"
    ))
  )

# Combined plotting function
plot_cs_grid <- function(df, axis_name) {
  
  df_axis <- df %>% filter(axis == axis_name)
  
  ggplot(df_axis, aes(x = lon, y = lat)) +
    
    # Full touching grid cells
    geom_tile(aes(fill = cs_value),
              color = "grey30",
              linewidth = 0.3) +
    
    # Blue = positive, Red = negative
    scale_fill_gradient2(
      name="cs score",
      low = "red",
      mid = "white",
      high = "blue",
      midpoint = 0,
      limits = c(-6.7, 6)
    ) +
    
    coord_fixed() +
    
    facet_grid(var_set ~ na_method) +
    
    theme_minimal(base_size = 15) +
    
    theme(
      legend.position = "right",
      strip.text = element_text(size = 14),
      axis.title = element_blank(),
      axis.text = element_blank(),
      axis.ticks = element_blank(),
      panel.grid = element_blank(),
      panel.spacing = unit(1.8, "lines"),
      panel.border = element_rect(
        colour = "grey30",
        fill = NA,
        linewidth = 0.6
      )
    )
}

# Create combined plot cs1
p_cs1 <- plot_cs_grid(cs_plot_data, "cs1")
p_cs1
ggsave(
  "Green_sahara_collapse/Outputs/Multivariate Morans/mega_cs1.png",
  p_cs1,
  width = 12,
  height = 16
)

# Combined plot cs2
p_cs2 <- plot_cs_grid(cs_plot_data, "cs2")
p_cs2

ggsave(
  "Green_sahara_collapse/Outputs/Multivariate Morans/mega_cs2.png",
  p_cs2,
  width = 12,
  height = 16
)

# Logical color alignment comparing CS1 and CS2 are mismatched
# Switch ALL signs of aligned CS1 dataset to fix
# Swap cs1 so that north is negative cs scores and south is positive
cs_aligned_final <- cs_aligned_final %>%
  mutate(
    cs_value = if_else(
      axis == "cs1",
      -cs_value,
      cs_value
    )
  )

write.csv(
  cs_aligned_final,
  "Green_sahara_collapse/Outputs/Multivariate Morans/cs_scores_significant_aligned_final.csv",
  row.names = FALSE
)

# Rerun for cs1
cs_plot_data <- cs_aligned_final %>%
  mutate(
    # Pretty labels
    var_set = recode(var_set,
                     "veg_all" = "All variables",
                     "veg_time" = "All per-unit-time",
                     "veg_stress_all" = "All per-unit-stress",
                     "veg_stress_seasonal_cycle_index" = "Stress: insolation SCI",
                     "veg_stress_precip" = "Stress: precipitation",
                     "veg_stress_temp" = "Stress: temperature"
    ),
    
    na_method = recode(na_method,
                       "v1_NA999999" = "NA 999,999",
                       "v2_DropColumns" = "Drop columns",
                       "v3_ReplaceBP2" = "Replace BP2"
    )
  )
# Dictate ordering
cs_plot_data <- cs_plot_data %>%
  mutate(
    var_set = factor(var_set, levels = c(
      "All variables",
      "All per-unit-time",
      "All per-unit-stress",
      "Stress: insolation SCI",
      "Stress: precipitation",
      "Stress: temperature"
    )),
    
    na_method = factor(na_method, levels = c(
      "NA 999,999",
      "Drop columns",
      "Replace BP2"
    ))
  )

p_cs1 <- plot_cs_grid(cs_plot_data, "cs1")
p_cs1

ggsave(
  "Green_sahara_collapse/Outputs/Multivariate Morans/mega_cs1.png",
  p_cs1,
  width = 12,
  height = 16
)

##########################################################################
##########################################################################
# Report and SI plots
# Tipping variables (breakpoint and hysteresis area variables) against cs scores
# Show tipping variables against Veg all cs scores 
# (subtest including all breakpoint and hysteresis variables)
# cs scores from NA method replaced BP2

cs_aligned_final<-read.csv("Green_sahara_collapse/Outputs/Multivariate Morans/cs_scores_significant_aligned_final.csv")
head(cs_aligned_final, n=20)

# Shared formatting for Panels 
report_theme <- function() {
  theme(
    axis.text = element_text(size = 16),
    axis.ticks = element_line(),
    
    strip.text = element_blank(),
    
    panel.spacing = unit(0.01, "lines"),
    
    plot.title = element_text(
      face = "bold",
      size = 26
    ),
    
    plot.subtitle = element_text(
      size = 18,
      margin = margin(b = 18)
    ),
    
    axis.title.x = element_text(size = 22),
    
    axis.title.y = element_text(
      size = 22,
      angle = 90
    ),
    
    legend.title = element_text(size = 22),
    legend.text = element_text(size = 20),
    
    legend.key.height = unit(1, "cm"),
    legend.key.width = unit(0.5, "cm")
  )
}

# Load CS score background
cs_background <- cs_aligned_final %>%
  filter(
    var_set == "veg_all",
    na_method == "v3_ReplaceBP2"
  ) %>%
  dplyr::select(
    grid_id,
    lon,
    lat,
    axis,
    cs_value
  ) %>%
  tidyr::pivot_wider(
    names_from = axis,
    values_from = cs_value
  ) %>%
  mutate(
    has_cs = TRUE
  )

# Create complete spatial grid
facet_grid <- expand.grid(
  lat = sort(unique(cs_background$lat)),
  lon = sort(unique(cs_background$lon))
)

# Join CS scores onto complete grid
cs_background <- facet_grid %>%
  left_join(
    cs_background,
    by = c("lat", "lon")
  ) %>%
  mutate(
    has_cs = !is.na(has_cs)
  )

# Load tipping variables
# Per-unit-time breakpoints
time_plot_1bp<-read.csv("Green_sahara_collapse/Outputs/Time/veg1/mega_plot_time_1bp.png_plot_data.csv")
time_plot_2bp<-read.csv("Green_sahara_collapse/Outputs/Time/veg2/mega_plot_time_2bp.png_plot_data.csv")

# Per-unit-stress breakpoints
vi_plot_1bp<-read.csv("Green_sahara_collapse/Outputs/Stress/vi1/mega_plot_1bp.png_plot_data.csv")
vi_plot_2bp<-read.csv("Green_sahara_collapse/Outputs/Stress/vi2/mega_plot_2bp.png_plot_data.csv")
head(vi_plot_2bp)

vp_plot_1bp<-read.csv("Green_sahara_collapse/Outputs/Stress/vp1/mega_plot_1bp.png_plot_data.csv")
vp_plot_2bp<-read.csv("Green_sahara_collapse/Outputs/Stress/vp2/mega_plot_2bp.png_plot_data.csv")
head(vp_plot_2bp)

vt_plot_1bp<-read.csv("Green_sahara_collapse/Outputs/Stress/vt1/mega_plot_1bp.png_plot_data.csv")
vt_plot_2bp<-read.csv("Green_sahara_collapse/Outputs/Stress/vt2/mega_plot_2bp.png_plot_data.csv")

# Hysteresis loops, plot data (lines), shade data (shaded area)
vi_plot_hyst<-read.csv("Green_sahara_collapse/Outputs/Hysteresis loops/vi2/plot_data_vi2.csv")
head(vi_plot_hyst)
vi_shade_hyst<-read.csv("Green_sahara_collapse/Outputs/Hysteresis loops/vi2/shade_data_vi2.csv")
head(vi_shade_hyst)

vp_plot_hyst<-read.csv("Green_sahara_collapse/Outputs/Hysteresis loops/vp2/plot_data_vp2.csv")
vp_shade_hyst<-read.csv("Green_sahara_collapse/Outputs/Hysteresis loops/vp2/shade_data_vp2.csv")
head(vp_plot_hyst)
summary(vp_plot_hyst$y)

vt_plot_hyst<-read.csv("Green_sahara_collapse/Outputs/Hysteresis loops/vt2/plot_data_vt2.csv")
vt_shade_hyst<-read.csv("Green_sahara_collapse/Outputs/Hysteresis loops/vt2/shade_data_vt2.csv")

# Prep cs background
# Ensure consistent facet ordering
cs_background$lat <- factor(
  cs_background$lat,
  levels = rev(sort(unique(cs_background$lat)))
)

# Function: Create cs score background
make_cs_background <- function() {
  ggplot() +
    
    geom_tile(
      data = cs_background,
      aes(
        x = 0.5,
        y = 0.5,
        fill = cs1
      )
    ) +
    
    scale_fill_gradient2(
      low = "red",
      mid = "white",
      high = "blue",
      midpoint = 0,
      limits= c(-6 , 6),
      name = "CS score",
      na.value="transparent"
    ) +
    
    facet_grid(lat ~ lon) +
    
    theme_void() +
    
    theme(
      strip.text = element_blank(),
      panel.spacing = unit(0.01, "lines"),
      legend.position = "right"
    )
}

# Identify the bottom left plot in each panel for axis ticks/labels
southwest_facet <- data.frame(
  lon = min(as.numeric(as.character(cs_background$lon))),
  lat = min(as.numeric(as.character(cs_background$lat)))
)

southwest_facet$lat <- factor(
  southwest_facet$lat,
  levels = levels(cs_background$lat)
)

# Report figure, Panel A
# Per-unit-time breakpoints on top of cs background
time_plot_2bp$lat <- factor(
  time_plot_2bp$lat,
  levels = rev(sort(unique(time_plot_2bp$lat)))
)

# Add axis labels only to southwest grid cell
# Axis limits for per-unit-time
time_limits <- time_plot_2bp %>%
  summarise(
    x_min = min(time_bp, na.rm = TRUE),
    x_max = max(time_bp, na.rm = TRUE),
    y_min = min(y_pred, na.rm = TRUE),
    y_max = max(y_pred, na.rm = TRUE)
  )

# X tick labels 
x_tick_labels <- data.frame(
  lon = min(as.numeric(as.character(cs_background$lon))),
  lat = min(as.numeric(as.character(cs_background$lat))),
  x = c(0, 1),
  y = c(-0.18, -0.18),
  label = c(
    round(time_limits$x_min),
    round(time_limits$x_max)
  )
)

x_tick_labels$lat <- factor(
  x_tick_labels$lat,
  levels = levels(cs_background$lat)
)

# Y tick labels
y_tick_labels <- data.frame(
  lon = min(as.numeric(as.character(cs_background$lon))),
  lat = min(as.numeric(as.character(cs_background$lat))),
  x = c(-0.18, -0.18),
  y = c(0, 1),
  label = c(
    round(time_limits$y_min),
    round(time_limits$y_max)
  )
)

y_tick_labels$lat <- factor(
  y_tick_labels$lat,
  levels = levels(cs_background$lat)
)

panel_A <- ggplot() +
  
  # CS-score backdrop
  geom_tile(
    data = cs_background %>%
      filter(has_cs == TRUE),
    aes(
      x = 0.5,
      y = 0.5,
      fill = cs1
    )
  ) +
  
  # segmented vegetation trajectory
  geom_line(
    data = time_plot_2bp,
    aes(
      x = scales::rescale(time_bp, to = c(0, 1)),
      y = scales::rescale(y_pred, to = c(0, 1)),
      group = grid_id
    ),
    colour = "black",
    linewidth = 0.8
  ) +
  
  scale_fill_gradient2(
    low = "red",
    mid = "white",
    high = "blue",
    midpoint = 0,
    limits= c(-6,6),
    name = "CS score"
  ) +
  
  theme_void() +
  report_theme() +
  
  scale_x_continuous(
    breaks = NULL
  ) +
  
  scale_y_continuous(
    breaks = NULL
  ) +
  
  facet_grid(
    lat ~ lon
  ) +
  
  geom_text(
    data = x_tick_labels,
    aes(
      x = x,
      y = y,
      label = label
    ),
    angle = 0,
    size = 8,
    inherit.aes = FALSE
  ) +
  
  geom_text(
    data = y_tick_labels,
    aes(
      x = x,
      y = y,
      label = label
    ),
    angle = 90,
    size = 8,
    inherit.aes = FALSE
  ) +
  
  coord_cartesian(
    xlim = c(-0.25, 1),
    ylim = c(-0.32, 1),
    clip = "off"
  ) +
  
  labs(title = "A. Per-unit-time breakpoints",
       subtitle = " ",
       x = "Time (yrs BP)",
       y = "Vegetation Cover"
  ) 

panel_A

ggsave(
  "Green_sahara_collapse/Outputs/Report plots/panel_A.png",
  panel_A,
  width = 12,
  height = 10,
  units = "in",
  dpi = 1200
)

make_hysteresis_panel <- function(plot_data, shade_data, title_text, x_label) {
  
  plot_data$lat <- factor(
    plot_data$lat,
    levels = rev(sort(unique(plot_data$lat)))
  )
  
  shade_data$lat <- factor(
    shade_data$lat,
    levels = rev(sort(unique(shade_data$lat)))
  )
  
  x_range <- range(c(plot_data$x, shade_data$x), na.rm = TRUE)
  y_range <- c(0, 1)
  
  # Restrict vegetation cover to valid plotting range
  plot_data <- plot_data %>%
    filter(y >= 0, y <= 1)
  
  shade_data <- shade_data %>%
    filter(ymin <= 1, ymax >= 0) %>%
    mutate(
      ymin = pmax(ymin, 0),
      ymax = pmin(ymax, 1)
    )
  
  # X tick labels
  x_tick_labels <- data.frame(
    lon = min(as.numeric(as.character(cs_background$lon))),
    lat = min(as.numeric(as.character(cs_background$lat))),
    x = c(min(x_range), max(x_range)),
    y = c(
      min(y_range) - 0.18 * diff(y_range),
      min(y_range) - 0.18 * diff(y_range)
    ),
    label = round(c(min(x_range), max(x_range)), 0)
  )
  
  x_tick_labels$lat <- factor(
    x_tick_labels$lat,
    levels = levels(cs_background$lat)
  )
  
  # Y tick labels
  y_tick_labels <- data.frame(
    lon = min(as.numeric(as.character(cs_background$lon))),
    lat = min(as.numeric(as.character(cs_background$lat))),
    x = c(
      min(x_range) - 0.18 * diff(x_range),
      min(x_range) - 0.18 * diff(x_range)
    ),
    y = c(min(y_range), max(y_range)),
    label = round(c(min(y_range), max(y_range)), 0)
  )
  
  y_tick_labels$lat <- factor(
    y_tick_labels$lat,
    levels = levels(cs_background$lat)
  )
  
  # CS background, excluding cells without a CS score record
  cs_background_plot <- cs_background %>%
    filter(has_cs == TRUE) %>%
    mutate(
      x_center = mean(x_range),
      y_center = mean(y_range)
    )
  
  ggplot() +
    
    # CS background
    geom_tile(
      data = cs_background_plot,
      aes(
        x = x_center,
        y = y_center,
        fill = cs1
      ),
      width = diff(x_range),
      height = diff(y_range)
    ) +
    
    # Hysteresis shading
    geom_ribbon(
      data = shade_data,
      aes(
        x = x,
        ymin = ymin,
        ymax = ymax,
        group = grid_id
      ),
      fill = "grey70",
      alpha = 0.5
    ) +
    
    # Forward trajectory
    geom_line(
      data = subset(plot_data, run == "forward"),
      aes(
        x = x,
        y = y,
        group = grid_id
      ),
      colour = "black",
      linewidth = 0.8
    ) +
    
    # Reverse trajectory
    geom_line(
      data = subset(plot_data, run == "reverse"),
      aes(
        x = x,
        y = y,
        group = grid_id
      ),
      colour = "red",
      linewidth = 0.8
    ) +
    
    scale_fill_gradient2(
      low = "red",
      mid = "white",
      high = "blue",
      midpoint = 0,
      limits = c(-6, 6),
      name = "CS score",
      na.value = "transparent"
    ) +
    
    # X tick labels
    geom_text(
      data = x_tick_labels,
      aes(
        x = x,
        y = y,
        label = label
      ),
      angle = 0,
      size = 8,
      inherit.aes = FALSE
    ) +
    
    # Y tick labels
    geom_text(
      data = y_tick_labels,
      aes(
        x = x,
        y = y,
        label = label
      ),
      angle = 90,
      size = 8,
      inherit.aes = FALSE
    ) +
    
    coord_cartesian(
      xlim = c(
        min(x_range) - 0.40 * diff(x_range),
        max(x_range)
      ),
      ylim = c(-0.40, 1),
      expand = FALSE,
      clip = "off"
    ) +
    
    theme_void() +
    report_theme() +
    
    scale_x_continuous(
      breaks = NULL
    ) +
    
    scale_y_continuous(
      breaks = NULL
    ) +
    
    facet_grid(
      lat ~ lon
    ) +
    
    labs(
      title = title_text,
      subtitle = " ",
      x = x_label,
      y = "Vegetation Cover"
    )
}

panel_B <- make_hysteresis_panel(
  vi_plot_hyst,
  vi_shade_hyst,
  "B. Vegetation Cover vs Insolation SCI",
  expression(Insolation~seasonal~cycle~index~(W/m^2))
)
panel_B

ggsave(
  "Green_sahara_collapse/Outputs/Report plots/panel_B.png",
  panel_B,
  width = 12,
  height = 10,
  units = "in",
  dpi = 1200
)

panel_C <- make_hysteresis_panel(
  vt_plot_hyst,
  vt_shade_hyst,
  "C. Vegetation Cover vs Temperature",
  expression(Temperature~(degree*C))
)
panel_C

ggsave(
  "Green_sahara_collapse/Outputs/Report plots/panel_C.png",
  panel_C,
  width = 12,
  height = 10,
  units = "in",
  dpi = 1200
)

panel_D <- make_hysteresis_panel(
  vp_plot_hyst,
  vp_shade_hyst,
  "D. Vegetation Cover vs Precipitation",
  "Precipitation (mm/day)"
)
panel_D

ggsave(
  "Green_sahara_collapse/Outputs/Report plots/panel_D.png",
  panel_D,
  width = 12,
  height = 10,
  units = "in",
  dpi = 1200
)

# Combine report figure
# increase margin size
panel_A <- panel_A +
  theme(plot.margin = margin(10, 10, 10, 10),
        legend.title = element_text(size = 16),
        legend.text = element_text(size = 14),
        legend.key.size = unit(1.2, "cm"))

panel_B <- panel_B +
  theme(plot.margin = margin(10, 10, 10, 10),
        legend.title = element_text(size = 16),
        legend.text = element_text(size = 14),
        legend.key.size = unit(1.2, "cm"))

panel_C <- panel_C +
  theme(plot.margin = margin(10, 10, 10, 10),
        legend.title = element_text(size = 16),
        legend.text = element_text(size = 14),
        legend.key.size = unit(1.2, "cm"))

panel_D <- panel_D +
  theme(plot.margin = margin(10, 10, 10, 10),
        legend.title = element_text(size = 16),
        legend.text = element_text(size = 14),
        legend.key.size = unit(1.2, "cm"))

figure_1 <- (
  panel_A | panel_B
) / (
  panel_C | panel_D
) +
  plot_layout(guides = "collect")
figure_1

dir.create(
  "Green_sahara_collapse/Outputs/Report plots",
  recursive = TRUE,
  showWarnings = FALSE
)

ggsave(
  "Green_sahara_collapse/Outputs/Report plots/report_cs_tipping_combined.png",
  figure_1,
  width = 16,
  height = 12,
  dpi = 1600
)

##########################################################################
# Similar combined figure for SI

# Functions
make_time_panel <- function(plot_data, title_text) {
  
  time_limits <- plot_data %>%
    summarise(
      x_min = min(time_bp, na.rm = TRUE),
      x_max = max(time_bp, na.rm = TRUE)
    )
  
  plot_data$lat <- factor(
    plot_data$lat,
    levels = rev(sort(unique(plot_data$lat)))
  )
  
  x_tick_labels <- data.frame(
    lon = min(as.numeric(as.character(cs_background$lon))),
    lat = min(as.numeric(as.character(cs_background$lat))),
    x = c(0,1),
    y = c(-0.30,-0.30),
    label = c(
      round(time_limits$x_min),
      round(time_limits$x_max)
    )
  )
  
  x_tick_labels$lat <- factor(
    x_tick_labels$lat,
    levels = levels(cs_background$lat)
  )
  
  y_tick_labels <- data.frame(
    lon = min(as.numeric(as.character(cs_background$lon))),
    lat = min(as.numeric(as.character(cs_background$lat))),
    x = c(-0.30,-0.30),
    y = c(0,1),
    label = c(0,1)
  )
  
  y_tick_labels$lat <- factor(
    y_tick_labels$lat,
    levels = levels(cs_background$lat)
  )
  
  ggplot() +
    
    # CS background
    geom_tile(
      data = cs_background %>%
        filter(has_cs == TRUE),
      aes(
        x = 0.5,
        y = 0.5,
        fill = cs1
      )
    ) +
    
    # breakpoint line
    geom_line(
      data = plot_data,
      aes(
        x = scales::rescale(time_bp, to = c(0,1)),
        y = scales::rescale(y_pred, to = c(0,1)),
        group = grid_id
      ),
      colour = "black",
      linewidth = 0.8
    ) +
    
    scale_fill_gradient2(
      low = "red",
      mid = "white",
      high = "blue",
      midpoint = 0,
      limits=c(-6,6),
      name = "CS score"
    ) +
    
    facet_grid(
      lat ~ lon
    ) +
    
    geom_text(
      data = x_tick_labels,
      aes(
        x = x,
        y = y,
        label = label
      ),
      size = 10,
      inherit.aes = FALSE
    ) +
    
    geom_text(
      data = y_tick_labels,
      aes(
        x = x,
        y = y,
        label = label
      ),
      size = 10,
      inherit.aes = FALSE
    ) +
    
    coord_cartesian(
      xlim = c(-0.40,1),
      ylim = c(-0.40,1),
      clip= "off"
    ) +
    
    theme_void() +
    
    theme(
      strip.text = element_blank(),
      panel.spacing = unit(0.02, "lines"),
      plot.title = element_text(face = "bold", size=30),
      plot.margin = margin(3,3,3,3),
      axis.title.x = element_text(
        size = 28,
      ),
      axis.title.y = element_text(
        size = 28,
        angle = 90
      )
    ) +
    
    labs(title = title_text,
         x = "Time (yrs BP)",
         y = "Vegetation Cover")
}

make_stress_panel <- function(plot_data, title_text, x_label) {
  
  stress_limits <- plot_data %>%
    summarise(
      x_min = min(x, na.rm = TRUE),
      x_max = max(x, na.rm = TRUE)
    )
  
  plot_data$lat <- factor(
    plot_data$lat,
    levels = rev(sort(unique(plot_data$lat)))
  )
  
  x_tick_labels <- data.frame(
    lon = min(as.numeric(as.character(cs_background$lon))),
    lat = min(as.numeric(as.character(cs_background$lat))),
    x = c(0,1),
    y = c(-0.30,-0.30),
    label = c(
      round(stress_limits$x_min),
      round(stress_limits$x_max)
    )
  )
  
  x_tick_labels$lat <- factor(
    x_tick_labels$lat,
    levels = levels(cs_background$lat)
  )
  
  y_tick_labels <- data.frame(
    lon = min(as.numeric(as.character(cs_background$lon))),
    lat = min(as.numeric(as.character(cs_background$lat))),
    x = c(-0.30,-0.30),
    y = c(0,1),
    label = c(0,1)
  )
  
  y_tick_labels$lat <- factor(
    y_tick_labels$lat,
    levels = levels(cs_background$lat)
  )
  
  plot_data$lat <- factor(
    plot_data$lat,
    levels = rev(sort(unique(plot_data$lat)))
  )
  
  ggplot() +
    
    # CS background
    geom_tile(
      data = cs_background %>%
        filter(has_cs == TRUE),
      aes(
        x = 0.5,
        y = 0.5,
        fill = cs1
      )
    ) +
    
    # breakpoint line
    geom_line(
      data = plot_data,
      aes(
        x = scales::rescale(x, to = c(0,1)),
        y = scales::rescale(y, to = c(0,1)),
        group = grid_id
      ),
      colour = "black",
      linewidth = 0.8
    ) +
    
    scale_fill_gradient2(
      low = "red",
      mid = "white",
      high = "blue",
      midpoint = 0,
      limits=c(-6,6),
      name = "CS score"
    ) +
    
    facet_grid(
      lat ~ lon
    ) +
    
    geom_text(
      data = x_tick_labels,
      aes(
        x = x,
        y = y,
        label = label
      ),
      size = 10,
      inherit.aes = FALSE
    ) +
    
    geom_text(
      data = y_tick_labels,
      aes(
        x = x,
        y = y,
        label = label
      ),
      size = 10,
      inherit.aes = FALSE
    ) +
    
    coord_cartesian(
      xlim = c(-0.40,1),
      ylim = c(-0.40,1),
      clip= "off",
    ) +
    
    theme_void() +
    
    theme(
      strip.text = element_blank(),
      panel.spacing = unit(0.02, "lines"),
      plot.title = element_text(face = "bold", size=30),
      plot.margin = margin(3,3,3,3),
      axis.title.x = element_text(
        size = 28,
      ),
      axis.title.y = element_text(
        size = 28,
        angle = 90
      )
    ) +
    
    labs(title = title_text,
         x=x_label,
         y="Vegetation Cover")
}

make_hysteresis_panel <- function(
    plot_data,
    shade_data,
    title_text,
    x_label) {
  
  stress_limits <- plot_data %>%
    summarise(
      x_min = min(x, na.rm = TRUE),
      x_max = max(x, na.rm = TRUE)
    )
  
  plot_data$lat <- factor(
    plot_data$lat,
    levels = rev(sort(unique(plot_data$lat)))
  )
  
  shade_data$lat <- factor(
    shade_data$lat,
    levels = rev(sort(unique(shade_data$lat)))
  )
  
  x_range <- range(c(plot_data$x, shade_data$x), na.rm = TRUE)
  y_range <- c(0,1)
  
  plot_data <- plot_data %>%
    filter(y >= 0, y <= 1)
  
  shade_data <- shade_data %>%
    filter(ymin <= 1, ymax >= 0) %>%
    mutate(
      ymin = pmax(ymin, 0),
      ymax = pmin(ymax, 1)
    )
  
  x_tick_labels <- data.frame(
    lon = min(as.numeric(as.character(cs_background$lon))),
    lat = min(as.numeric(as.character(cs_background$lat))),
    x = c(min(x_range), max(x_range)),
    y = c(-0.30,-0.30),
    label = c(
      round(stress_limits$x_min),
      round(stress_limits$x_max)
    )
  )
  
  x_tick_labels$lat <- factor(
    x_tick_labels$lat,
    levels = levels(cs_background$lat)
  )
  
  y_tick_labels <- data.frame(
    lon = min(as.numeric(as.character(cs_background$lon))),
    lat = min(as.numeric(as.character(cs_background$lat))),
    x = c(
      min(x_range) - 0.30 * diff(x_range),
      min(x_range) - 0.30 * diff(x_range)
    ),
    y = c(0,1),
    label = c(0,1)
  )
  
  y_tick_labels$lat <- factor(
    y_tick_labels$lat,
    levels = levels(cs_background$lat)
  )
  
  cs_background_plot <- cs_background %>%
    filter(has_cs == TRUE) %>%
    mutate(
      x_center = mean(x_range),
      y_center = mean(y_range)
    )
  
  ggplot() +
    
    # CS backdrop
    geom_tile(
      data = cs_background_plot,
      aes(
        x = x_center,
        y = y_center,
        fill = cs1
      ),
      width = diff(x_range),
      height = diff(y_range)
    ) +
    
    # shaded hysteresis area
    geom_ribbon(
      data = shade_data,
      aes(x = x, ymin = ymin, ymax = ymax, group = grid_id),
      fill = "grey70",
      alpha = 0.5
    ) +
    
    # forward
    geom_line(
      data = subset(plot_data, run == "forward"),
      aes(x = x, y = y, group = grid_id),
      colour = "black",
      linewidth = 0.8
    ) +
    
    # reverse
    geom_line(
      data = subset(plot_data, run == "reverse"),
      aes(x = x, y = y, group = grid_id),
      colour = "red",
      linewidth = 0.8
    ) +
    
    scale_fill_gradient2(
      low = "red",
      mid = "white",
      high = "blue",
      midpoint = 0,
      limits=c(-6,6),
      name = "CS score"
    ) +
    
    facet_grid(
      lat ~ lon
    ) +
    
    geom_text(
      data = x_tick_labels,
      aes(
        x = x,
        y = y,
        label = label
      ),
      size = 10,
      inherit.aes = FALSE
    ) +
    
    geom_text(
      data = y_tick_labels,
      aes(
        x = x,
        y = y,
        label = label
      ),
      size = 10,
      inherit.aes = FALSE
    ) +
    
    coord_cartesian(
      xlim = c(
        min(x_range) - 0.40 * diff(x_range),
        max(x_range)
      ),
      ylim = c(
        -0.40,
        1
      ),
      expand = FALSE,
      clip = "off"
    )+
    
    theme_void() +
    
    theme(
      strip.text = element_blank(),
      panel.spacing = unit(0.02, "lines"),
      plot.title = element_text(face = "bold", size=30),
      plot.margin = margin(3,3,3,3),
      axis.title.x = element_text(
        size = 28,
      ),
      axis.title.y = element_text(
        size = 28,
        angle = 90
      )
    ) +
    
    labs(title = title_text,
         y="Vegetation Cover",
         x=x_label)
}

dir.create(
  "Green_sahara_collapse/Outputs/Report plots/SI tipping variable combined plot",
  recursive = TRUE,
  showWarnings = FALSE
)

# Create panels
panel_A <- make_time_panel(time_plot_1bp, "A. Time 1 BP")
panel_B <- make_time_panel(time_plot_2bp, "B. Time 2 BP")
panel_A

ggsave(
  "Green_sahara_collapse/Outputs/Report plots/SI tipping variable combined plot/panel_A.png",
  panel_A,
  width = 10,
  height = 10,
  units = "in",
  dpi = 1200
)

panel_B

ggsave(
  "Green_sahara_collapse/Outputs/Report plots/SI tipping variable combined plot/panel_B.png",
  panel_B,
  width = 10,
  height = 10,
  units = "in",
  dpi = 1200
)

# make space for the axis labels 

panel_C <- make_stress_panel(vi_plot_1bp, 
                             "C. Insolation SCI 1 BP", 
                             expression(Insolation~seasonal~cycle~index~(W/m^2)))
panel_D <- make_stress_panel(vi_plot_2bp, 
                             "D. Insolation SCI 2 BP", 
                             expression(Insolation~seasonal~cycle~index~(W/m^2)))
panel_C

ggsave(
  "Green_sahara_collapse/Outputs/Report plots/SI tipping variable combined plot/panel_C.png",
  panel_C,
  width = 10,
  height = 10,
  units = "in",
  dpi = 1200
)

panel_D

ggsave(
  "Green_sahara_collapse/Outputs/Report plots/SI tipping variable combined plot/panel_D.png",
  panel_D,
  width = 10,
  height = 10,
  units = "in",
  dpi = 1200
)

panel_E <- make_stress_panel(vt_plot_1bp, 
                             "E. Temperature 1 BP",
                             expression(Temperature~(degree*C)))
panel_F <- make_stress_panel(vt_plot_2bp, 
                             "F. Temperature 2 BP",
                             expression(Temperature~(degree*C)))
panel_E

ggsave(
  "Green_sahara_collapse/Outputs/Report plots/SI tipping variable combined plot/panel_E.png",
  panel_E,
  width = 10,
  height = 10,
  units = "in",
  dpi = 1200
)

panel_F

ggsave(
  "Green_sahara_collapse/Outputs/Report plots/SI tipping variable combined plot/panel_F.png",
  panel_F,
  width = 10,
  height = 10,
  units = "in",
  dpi = 1200
)

panel_G <- make_stress_panel(vp_plot_1bp, 
                             "G. Precipitation 1 BP",
                             "Precipitation (mm/day)")
panel_H <- make_stress_panel(vp_plot_2bp, 
                             "H. Precipitation 2 BP",
                             "Precipitation mm/day")
panel_G

ggsave(
  "Green_sahara_collapse/Outputs/Report plots/SI tipping variable combined plot/panel_G.png",
  panel_G,
  width = 10,
  height = 10,
  units = "in",
  dpi = 1200
)

panel_H

ggsave(
  "Green_sahara_collapse/Outputs/Report plots/SI tipping variable combined plot/panel_H.png",
  panel_H,
  width = 10,
  height = 10,
  units = "in",
  dpi = 1200
)

panel_I <- make_hysteresis_panel(
  vi_plot_hyst,
  vi_shade_hyst,
  "I. Insolation SCI Hysteresis",
  expression(Insolation~seasonal~cycle~index~(W/m^2))
)
panel_I

ggsave(
  "Green_sahara_collapse/Outputs/Report plots/SI tipping variable combined plot/panel_I.png",
  panel_I,
  width = 10,
  height = 10,
  units = "in",
  dpi = 1200
)

panel_J <- make_hysteresis_panel(
  vt_plot_hyst,
  vt_shade_hyst,
  "J. Temperature Hysteresis",
  expression(Temperature~(degree*C))
)
panel_J

ggsave(
  "Green_sahara_collapse/Outputs/Report plots/SI tipping variable combined plot/panel_J.png",
  panel_J,
  width = 10,
  height = 10,
  units = "in",
  dpi = 1200
)

panel_K <- make_hysteresis_panel(
  vp_plot_hyst,
  vp_shade_hyst,
  "K. Precipitation Hysteresis",
  "Precipitation (mm/day)"
)
panel_K

ggsave(
  "Green_sahara_collapse/Outputs/Report plots/SI tipping variable combined plot/panel_K.png",
  panel_K,
  width = 10,
  height = 10,
  units = "in",
  dpi = 1200
)

# Combine
si_figure <- (
  panel_A | panel_B | panel_C
) / (
  panel_D | panel_E | panel_F
) / (
  panel_G | panel_H | panel_I
) / (
  panel_J | panel_K | plot_spacer()
) +
  plot_layout(guides = "collect")
si_figure

# Save
ggsave(
  "Green_sahara_collapse/Outputs/Report plots/SI tipping variable combined plot/SI_11_panel_figure.png",
  si_figure,
  width = 18,
  height = 15,
  dpi = 1500
)

################################################################################
################################################################################
# Environmental variable regression 
# Read environmental datasets
# One for soil variables and one for orography variables

# Load soil data
soil_df<-read.csv("Green_sahara_collapse/Input data/combined_soil_variables.csv")
head(soil_df)

# Load orography data
orography_df<-read.csv("Green_sahara_collapse/Input data/combined_orography_variables.csv")
head(orography_df)

# Only two variables change overtime, soil carbon and surface elevation
# Take the first soil carbon and surface elevation variables (start of time series)
# Take the first of the other variables too (these are constant though)
# (highest time_bp value)

soil_first <- soil_df %>%
  group_by(grid_id) %>%
  slice_max(order_by = time_bp, n = 1, with_ties = FALSE) %>%
  ungroup()

orography_first <- orography_df %>%
  group_by(grid_id) %>%
  slice_max(order_by = time_bp, n = 1, with_ties = FALSE) %>%
  ungroup()

combined_env <- soil_first %>%
  left_join(orography_first, by = c("grid_id", "lat", "lon"))

head(combined_env)

combined_env <- combined_env %>%
  dplyr::select(-time_bp.x, -time_bp.y)

write.csv(combined_env, "Green_sahara_collapse/Outputs/combined_soil_orography_variables_first_timestep.csv", row.names = FALSE)

# Calculate global distance to sea
# Load vegetation data & build a global land/sea mask
# Open NetCDF 
nc <- nc_open("Green_sahara_collapse/Input data/xokm.fracPFTs_mm_srf.monthly.nc")

lat <- ncvar_get(nc, "latitude")
lon <- ncvar_get(nc, "longitude")
fracPFT <- ncvar_get(nc, "fracPFTs_mm_srf")  # [lon, lat, time]

nc_close(nc)

# Adjust longitudes to -180–180
lon <- ifelse(lon > 180, lon - 360, lon)

# Dimensions
ntime <- dim(fracPFT)[3]

# Land / Sea classification (majority rule over time) 
# is land if veg cover is NA for more than 50% of timesteps
is_land <- apply(
  fracPFT,
  c(1,2),
  function(x) mean(!is.na(x)) > 0.1
)

is_sea <- !is_land

# Convert land and sea grids to coordinate tables
# Create full coordinate grid
grid_df <- expand.grid(
  lon = lon,
  lat = lat
) %>%
  mutate(
    is_land = as.vector(is_land),
    is_sea  = as.vector(is_sea)
  )

land_df <- grid_df %>% filter(is_land)
sea_df  <- grid_df %>% filter(is_sea)

land_coords <- as.matrix(land_df[, c("lon", "lat")])
sea_coords  <- as.matrix(sea_df[, c("lon", "lat")])

dist_mat <- geosphere::distm(
  land_coords,
  sea_coords,
  fun = geosphere::distHaversine
)

min_dist_km <- apply(dist_mat, 1, min, na.rm = TRUE) / 1000

land_df <- land_df %>%
  mutate(distance_to_sea_km = min_dist_km)

land_df <- land_df %>%
  mutate(
    coastal = distance_to_sea_km < 300,
    distance_to_sea_km = ifelse(coastal, 0, distance_to_sea_km)
  )

global_distance_to_sea <- grid_df %>%
  left_join(
    land_df %>% dplyr::select(lon, lat, distance_to_sea_km),
    by = c("lon", "lat")
  )

# Quick visual check
ggplot(global_distance_to_sea, aes(lon, lat, fill = distance_to_sea_km)) +
  geom_raster() +
  scale_fill_viridis_c(na.value = "grey80") +
  coord_equal() +
  theme_minimal(base_size=14) +
  labs(fill = "Distance to sea (km)")

global_distance_to_sea

distance_to_sea_global <- global_distance_to_sea %>%
  dplyr::select(lon, lat, distance_to_sea_km)

write.csv(
  distance_to_sea_global,
  "Green_sahara_collapse/Outputs/global_distance_to_sea.csv",
  row.names = FALSE)

# Clip to our Sahara region
distance_to_sea_sahara <- distance_to_sea_global %>%
  filter(
    lat >= 20 & lat <= 30,
    lon >= -20 & lon <= 5)

write.csv(distance_to_sea_sahara,"Green_sahara_collapse/Outputs/distance_to_sea_sahara.csv",
          row.names = FALSE)

# Add distance from the sea variable to our environmental variable and CS score dataset
head(distance_to_sea_sahara)
combined_env_sahara <- combined_env %>%
  left_join(distance_to_sea_sahara, by = c("lat", "lon")) 

write.csv(combined_env_sahara,"Green_sahara_collapse/Outputs/combined_environmental_variables_sahara.csv",
          row.names = FALSE)
head(combined_env_sahara)

# Combine environmental variables with the significant cs scores for Sahara region
cs_aligned_final<-read.csv("Green_sahara_collapse/Outputs/Multivariate Morans/cs_scores_significant_aligned_final.csv")

head(cs_aligned_final)
combined_env_signif_cs_sahara <- combined_env_sahara %>%
  left_join(cs_aligned_final, by = c("grid_id", "lat", "lon"))

write.csv(combined_env_signif_cs_sahara, "Green_sahara_collapse/Outputs/combined_env_with_signif_cs_scores_sahara.csv", row.names = FALSE)

# Visual check first soil carbon with a map
soil_carbon_map <- ggplot(
  combined_env_sahara,
  aes(x = lon, y = lat, fill = soil_carbon_kg_c_per_m2)
) +
  geom_tile() +
  scale_fill_viridis_c(
    name = expression(Soil~carbon~(kg~C/m^2)),
    option = "magma",
    na.value = "transparent"
  ) +
  scale_x_continuous(name = "Longitude") +
  scale_y_continuous(name = "Latitude") +
  coord_equal() +
  labs(
    title = "Spatial Distribution of Soil Carbon\n(9000 yrs BP)",
    x = "Longitude",
    y = "Latitude"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 26, face = "bold"),
    axis.title = element_text(size = 22),
    axis.text = element_text(size = 20),
    legend.title = element_text(size = 20),
    legend.text = element_text(size = 16),
    panel.grid = element_blank()
  )

soil_carbon_map

# Save
ggsave(
  "Green_sahara_collapse/Outputs/Report plots/SI_soil_carbon_map.png",
  soil_carbon_map,
  width = 18,
  height = 15,
  dpi = 1200
)

################################################################################
################################################################################
# Take ready dataset: combined_env_signif_cs_sahara 
# Start PCA and OLS regression

# High correlation amongst the soil variables and amongst the orography variables
# Run a PCA on these variables
# Keep out surface elevation, soil carbon, and distance to the sea
# Soil carbon and surface elevation are the ones that varied over time (start of time series taken)
# and distance to sea was not part of the model, we calculated ourselves, not highly correlated

combined_env_sahara<-read.csv("Green_sahara_collapse/Outputs/combined_environmental_variables_sahara.csv")

cs_aligned_final<-read.csv("Green_sahara_collapse/Outputs/Multivariate Morans/cs_scores_significant_aligned_final.csv")

# Run PCA
df_pred <- combined_env_sahara %>%
  dplyr::select(-grid_id, -lat, -lon,
         -surface_elevation,
         -soil_carbon_kg_c_per_m2,
         -distance_to_sea_km)

pca_out <- prcomp(df_pred, scale. = TRUE)

# Attach PCs to environmental dataset
pc_scores <- as.data.frame(pca_out$x[, 1:2])
colnames(pc_scores) <- c("PC1", "PC2")

env_with_pcs <- bind_cols(combined_env_sahara, pc_scores)

# Make plots of PCA loadings for SI
loadings_df <- as.data.frame(pca_out$rotation[, 1:2])

loadings_df$variable <- rownames(loadings_df)

loadings_long <- loadings_df %>%
  pivot_longer(
    cols = c(PC1, PC2),
    names_to = "PC",
    values_to = "loading"
  )

# Rename variables
loadings_long <- loadings_long %>%
  mutate(
    variable_label = recode(
      variable,
      
      "vol_smc_at_wilting" =
        "Volumetric soil moisture\nat wilting",
      
      "vol_smc_at_critical_point" =
        "Volumetric soil moisture\nat critical point",
      
      "vol_smc_at_field_capacity" =
        "Volumetric soil moisture\nat field capacity",
      
      "vol_smc_at_saturation" =
        "Volumetric soil moisture\nat saturation",
      
      "clapp_hornberger_b" =
        "Clapp-Hornberger b",
      
      "thermal_conductivity" =
        "Thermal conductivity",
      
      "sat_soil_conductivity" =
        "Saturated soil\nconductivity",
      
      "thermal_capacity" =
        "Thermal capacity",
      
      "saturated_soil_water_suction" =
        "Saturated soil\nwater suction",
      
      "soil_albedo" =
        "Soil albedo",
      
      "stdev_global_surface_elevation" =
        "Elevation Standard\nDeviation",
      
      "gradient_xx" =
        "Topographic gradient xx",
      
      "gradient_xy" =
        "Topographic gradient xy",
      
      "gradient_yy" =
        "Topographic gradient yy",
      
      "surface_roughness" =
        "Surface roughness",
      
      "half_peak_to_trough_ht" =
        "Half peak-to-\ntrough height"
    )
  )

# Plot
p_loadings <- ggplot(
  loadings_long,
  aes(
    x = PC,
    y = variable_label,
    fill = loading
  )
) +
  geom_tile(color = "white") +
  geom_text(
    aes(label = round(loading, 2)),
    size = 4
  ) +
  scale_fill_gradient2(
    low = "orange",
    mid = "white",
    high = "purple3",
    midpoint = 0
  ) +
  labs(
    x = NULL,
    y = NULL,
    fill = "Loading"
  ) +
  theme_minimal(base_size = 16)

p_loadings

ggsave("Green_sahara_collapse/Outputs/Report plots/pc_loadings.png",
       p_loadings, width = 8, height = 11, dpi = 800)

# Scree plot for the SI
var_exp <- summary(pca_out)$importance

pc_var <- data.frame(
  PC = paste0(
    "PC",
    seq_len(ncol(pca_out$rotation))
  ),
  Variance =
    100 * var_exp[2, ]
)

# Plot
p_scree <- ggplot(
  pc_var,
  aes(
    x = reorder(PC, seq_along(PC)),
    y = Variance
  )
) +
  geom_col() +
  theme_minimal(base_size = 16) +
  labs(
    x = "Principal component",
    y = "Variance explained (%)"
  )

p_scree

ggsave("Green_sahara_collapse/Outputs/Report plots/pc_scree_plot.png",
       p_scree, width = 14, height = 8, dpi = 800)

# Join to CS dataset
combined_env_signif_cs_sahara <- cs_aligned_final %>%
  left_join(env_with_pcs, by = "grid_id")

run_pc_regressions <- function(df) {
  
  coef_list   <- list()
  r2_list     <- list()
  model_list  <- list()   
  
  for (vs in unique(df$var_set)) {
    for (nm in unique(df$na_method)) {
      for (ax in unique(df$axis)) {
        
        df_sub <- df %>%
          filter(
            var_set == vs,
            na_method == nm,
            axis == ax
          )
        
        if (nrow(df_sub) < 5) next
        
        model <- lm(
          cs_value ~ PC1 + PC2 +
            soil_carbon_kg_c_per_m2 +
            surface_elevation +
            distance_to_sea_km,
          data = df_sub
        )
        
        name <- paste(vs, nm, ax, sep = "_")
        
        # Store model
        model_list[[name]] <- model
        
        coef_list[[name]] <-
          broom::tidy(model) %>%
          filter(term != "(Intercept)") %>%
          mutate(
            sig = case_when(
              p.value < 0.001 ~ "***",
              p.value < 0.01  ~ "**",
              p.value < 0.05  ~ "*",
              TRUE ~ ""
            ),
            var_set   = vs,
            na_method = nm,
            axis      = ax
          )
        
        r2_list[[name]] <-
          broom::glance(model) %>%
          dplyr::select(r.squared, adj.r.squared, p.value) %>%
          mutate(
            var_set   = vs,
            na_method = nm,
            axis      = ax
          )
      }
    }
  }
  
  list(
    coefficients = bind_rows(coef_list),
    r2           = bind_rows(r2_list),
    models       = model_list   
  )
}

# Standardise predictors (z-scoring)
combined_env_signif_cs_sahara_scaled <- combined_env_signif_cs_sahara %>%
  mutate(across(
    c(PC1, PC2,
      soil_carbon_kg_c_per_m2,
      surface_elevation,
      distance_to_sea_km),
    ~ as.numeric(scale(.))
  ))


# Run the regression
reg_results <- run_pc_regressions(combined_env_signif_cs_sahara_scaled)

final_results <- reg_results$coefficients
r2_results    <- reg_results$r2
models_list   <- reg_results$models


final_results <- final_results %>%
  mutate(
    term = factor(term,
                  levels = c(
                    "PC1", "PC2",
                    "soil_carbon_kg_c_per_m2",
                    "surface_elevation",
                    "distance_to_sea_km"
                  )
    )
  )
head(final_results)
head(r2_results)
head(models_list)

print(r2_results, n=30)

# Mean r squared for CS1 vs CS2
r2_results_means<-r2_results %>%
  group_by(axis) %>%
  summarise(mean_r2 = mean(r.squared, na.rm = TRUE))
r2_results_means

r2_results_means_veg_all<-r2_results %>%
  filter(var_set=="veg_all")%>%
  group_by(axis) %>%
  summarise(mean_r2 = mean(r.squared, na.rm = TRUE))
r2_results_means_veg_all

write.csv(final_results, "Green_sahara_collapse/Outputs/OLS regression/ols_final_results.csv", row.names = FALSE)
write.csv(r2_results, "Green_sahara_collapse/Outputs/OLS regression/ols_r2_results.csv", row.names = FALSE)

##### Save the results

# Plot results
# Create plot labels
final_results <- final_results %>%
  mutate(
    
    # NA method labels
    na_method = case_when(
      na_method == "v1_NA999999" ~ "NA 999,999",
      na_method == "v2_DropColumns" ~ "Drop Columns",
      na_method == "v3_ReplaceBP2" ~ "Replace BP2",
      TRUE ~ na_method),
    
    # Predictor labels
    term_label = recode(term,
                        "PC1" = "PC1",
                        "PC2" = "PC2",
                        "soil_carbon_kg_c_per_m2" = "Soil carbon",
                        "surface_elevation" = "Surface elevation",
                        "distance_to_sea_km" = "Distance to the sea"),
    
    # Variable set labels
    var_set = recode(var_set,
                     "veg_all" = "All variables",
                     "veg_time" = "All per-unit-time",
                     "veg_stress_all" = "All per-unit-stress",
                     "veg_stress_seasonal_cycle_index" = "Per-unit-stress: insolation SCI",
                     "veg_stress_precip" = "Per-unit-stress: precipitation",
                     "veg_stress_temp" = "Per-unit-stress: temperature"),
    
    # Axis labels
    axis = recode(axis,
                  "CS1" = "CS1",
                  "CS2" = "CS2"))

# Dictate ordering
final_results <- final_results %>%
  mutate(
    term_label = factor(term_label,
                        levels = c(
                          "Soil carbon",
                          "Surface elevation",
                          "Distance to the sea",
                          "PC1",
                          "PC2"
                        )),
    
    var_set = factor(var_set,
                     levels = c(
                       "All variables",
                       "All per-unit-time",
                       "All per-unit-stress",
                       "Per-unit-stress: insolation SCI",
                       "Per-unit-stress: precipitation",
                       "Per-unit-stress: temperature"
                     )))

# Split dataset into two, to make to make graphs
tail(final_results$na_method)
df_v1 <- final_results %>%
  filter(na_method == "Replace BP2")

df_v2 <- final_results %>%
  filter(na_method != "Replace BP2")
head(df_v2)

# Plotting function
make_plot <- function(df) {
  
  # Create all possible combinations
  full_grid <- expand.grid(
    var_set = levels(df$var_set),
    term_label = levels(df$term_label),
    axis = unique(df$axis),
    na_method = unique(df$na_method)
  )
  
  # Join actual results onto full grid
  df_plot <- full_grid %>%
    left_join(
      df,
      by = c("var_set", "term_label", "axis", "na_method")
    )
  
  ggplot(df_plot,
         aes(x = var_set,
             y = term_label,
             fill = estimate)) +
    
    geom_tile(color = "white") +
    
    geom_text(
      aes(label = sig),
      size = 5,
      fontface = "bold",
      na.rm = TRUE
    ) +
    
    scale_fill_gradient2(
      low = "orange",
      mid = "white",
      high = "purple3",
      midpoint = 0,
      na.value = "grey70"   # blank cells
    ) +
    
    facet_grid(axis ~ na_method,
               drop = FALSE) +
    
    labs(
      x = "Variable set",
      y = "Predictor",
      fill = "Effect size"
    ) +
    
    scale_y_discrete(
      limits = rev(levels(df$term_label)),
      drop = FALSE
    ) +
    
    scale_x_discrete(
      drop = FALSE
    ) +
    
    theme_minimal(base_size = 16) +
    
    theme(
      axis.text.x = element_text(
        angle = 45,
        hjust = 1,
        size = 16
      ),
      
      axis.text.y = element_text(
        size = 16
      ),
      
      axis.title.x = element_text(
        size = 18,
        face = "bold"
      ),
      
      axis.title.y = element_text(
        size = 18,
        face = "bold"
      ),
      
      strip.text = element_text(
        size = 20,
        face = "bold"
      ),
      
      panel.grid = element_blank(),
      
      panel.border = element_rect(
        colour = "grey40",
        fill = NA,
        linewidth = 0.6
      )
    )
}

p_v1 <- make_plot(df_v1)
p_v2 <- make_plot(df_v2)

p_v1
p_v2

dir.create(
  "Green_sahara_collapse/Outputs/OLS regression",
  recursive = TRUE,
  showWarnings = FALSE
)

# Save plots
ggsave("Green_sahara_collapse/Outputs/OLS regression/regression_plot_BP2_Replaced.png",
       p_v1, width = 11, height = 9, dpi = 300)

ggsave("Green_sahara_collapse/Outputs/OLS regression/regression_plot_DropColumns_and_NA999999.png",
       p_v2, width = 11, height = 9, dpi = 300)

#######################################################################################
###############################################################################
# Stats for report
# All possible grid cells
all_grid_ids <- c(
  4, 5, 6, 7, 10, 11, 12, 13, 14,
  17, 18, 19, 20, 21, 23, 24, 25,
  26, 27, 28, 30, 31, 32, 33, 34, 35
)

# Breakpoint range and mean 
########################################
# Per-unit-time
######### Up to 1 bp
time_1bp<-read.csv("Green_sahara_collapse/Outputs/Time/veg1/all_grids_veg_by_time_1bp_summary.csv")

# Count number of bps for each grid cell
bp_counts <- time_1bp %>%
  group_by(grid_id) %>%
  summarise(
    n_breakpoints = n(),
    .groups = "drop"
  )

# Add missing grid cells (those with 0 breakpoints)
bp_counts_full <- tibble(grid_id = all_grid_ids) %>%
  left_join(bp_counts, by = "grid_id") %>%
  mutate(
    n_breakpoints = ifelse(
      is.na(n_breakpoints),
      0,
      n_breakpoints
    )
  )

# Summary table
bp_summary <- bp_counts_full %>%
  count(n_breakpoints) %>%
  arrange(n_breakpoints)

bp_summary

time_1bp_summary<-time_1bp %>%
  summarise(bp_min=min(time_bp),
            bp_max=max(time_bp),
            bp_mean=mean(time_bp),
            bp_sd= sd(time_bp))
time_1bp_summary

time_fa_1bp<-read.csv("Green_sahara_collapse/Outputs/Time/veg1/veg_by_time_1bp_full_area_summary.csv")
head(time_fa_1bp)

#########
# Up to 2 bps
time_2bp<-read.csv("Green_sahara_collapse/Outputs/Time/veg2/all_grids_veg_by_time_2bp_summary.csv")
head(time_2bp)

# Count number of bps for each grid cell
bp_counts <- time_2bp %>%
  group_by(grid_id) %>%
  summarise(
    n_breakpoints = n(),
    .groups = "drop"
  )

# Add missing grid cells (those with 0 breakpoints)
bp_counts_full <- tibble(grid_id = all_grid_ids) %>%
  left_join(bp_counts, by = "grid_id") %>%
  mutate(
    n_breakpoints = ifelse(
      is.na(n_breakpoints),
      0,
      n_breakpoints
    )
  )

# Summary table
bp_summary <- bp_counts_full %>%
  count(n_breakpoints) %>%
  arrange(n_breakpoints)

bp_summary

time_2bp <- time_2bp %>%
  group_by(grid_id) %>%
  arrange(desc(time_bp), .by_group = TRUE) %>%
  
  # dynamically label rows
  mutate(breakpoint = paste0("bp", row_number())) %>%
  
  pivot_wider(
    names_from = breakpoint,
    values_from = time_bp
  ) %>%
  
  mutate(
    transition_duration = bp1 - bp2
  ) %>%
  
  ungroup()
print(time_2bp, n=26)

time_2bp_summary <- time_2bp %>%
  summarise(
    
    bp1_min  = min(bp1, na.rm = TRUE),
    bp1_max  = max(bp1, na.rm = TRUE),
    bp1_mean = mean(bp1, na.rm = TRUE),
    bp1_sd   = sd(bp1, na.rm = TRUE),
    
    bp2_min  = min(bp2, na.rm = TRUE),
    bp2_max  = max(bp2, na.rm = TRUE),
    bp2_mean = mean(bp2, na.rm = TRUE),
    bp2_sd   = sd(bp2, na.rm = TRUE),
    
    td_min   = min(transition_duration, na.rm = TRUE),
    td_max   = max(transition_duration, na.rm = TRUE),
    td_mean  = mean(transition_duration, na.rm = TRUE),
    td_sd    = sd(transition_duration, na.rm = TRUE)
  )

time_2bp_summary

time_fa_2bp<-read.csv("Green_sahara_collapse/Outputs/Time/veg2/veg_by_time_2bp_full_area_summary.csv")
head(time_fa_2bp)
time_fa_2bp <- time_fa_2bp %>%
  arrange(desc(time_bp), .by_group = TRUE) %>%
  mutate(breakpoint = c("bp1", "bp2")) %>%
  pivot_wider(names_from = breakpoint, values_from = time_bp) %>%
  mutate(transition_duration = bp1 - bp2) %>%
  ungroup()
time_fa_2bp

########################################
# Per-unit-stress
######### Insolation seasonal cycle index
######### Up to 1 bp
seasonal_cycle_index_1bp<-read.csv("Green_sahara_collapse/Outputs/Stress/vi1/all_grids_veg_by_seasonal_cycle_index_1bp_summary.csv")
head(seasonal_cycle_index_1bp)

# Count number of bps for each grid cell
bp_counts <- seasonal_cycle_index_1bp %>%
  group_by(grid_id) %>%
  summarise(
    n_breakpoints = n(),
    .groups = "drop"
  )

# Add missing grid cells (those with 0 breakpoints)
bp_counts_full <- tibble(grid_id = all_grid_ids) %>%
  left_join(bp_counts, by = "grid_id") %>%
  mutate(
    n_breakpoints = ifelse(
      is.na(n_breakpoints),
      0,
      n_breakpoints
    )
  )

# Summary table
bp_summary <- bp_counts_full %>%
  count(n_breakpoints) %>%
  arrange(n_breakpoints)

bp_summary

seasonal_cycle_index_1bp_summary<-seasonal_cycle_index_1bp %>%
  summarise(bp_min=min(time_bp),
            bp_max=max(time_bp),
            bp_mean=mean(time_bp),
            bp_sd= sd(time_bp))
seasonal_cycle_index_1bp_summary

seasonal_cycle_index_fa_1bp<-read.csv("Green_sahara_collapse/Outputs/Stress/vi1/veg_by_seasonal_cycle_index_1bp_full_area_summary.csv")
head(seasonal_cycle_index_fa_1bp)

#########
# Up to 2 bps
seasonal_cycle_index_2bp<-read.csv("Green_sahara_collapse/Outputs/Stress/vi2/all_grids_veg_by_seasonal_cycle_index_2bp_summary.csv")
head(seasonal_cycle_index_2bp)

# Count number of bps for each grid cell
bp_counts <- seasonal_cycle_index_2bp %>%
  group_by(grid_id) %>%
  summarise(
    n_breakpoints = n(),
    .groups = "drop"
  )

# Add missing grid cells (those with 0 breakpoints)
bp_counts_full <- tibble(grid_id = all_grid_ids) %>%
  left_join(bp_counts, by = "grid_id") %>%
  mutate(
    n_breakpoints = ifelse(
      is.na(n_breakpoints),
      0,
      n_breakpoints
    )
  )

# Summary table
bp_summary <- bp_counts_full %>%
  count(n_breakpoints) %>%
  arrange(n_breakpoints)

bp_summary

seasonal_cycle_index_2bp <- seasonal_cycle_index_2bp %>%
  group_by(grid_id) %>%
  
  # dynamically label rows
  mutate(breakpoint = paste0("bp", row_number())) %>%
  
  pivot_wider(
    names_from = breakpoint,
    values_from = time_bp
  ) %>%
  
  mutate(
    transition_duration = bp1 - bp2
  ) %>%
  
  ungroup()

seasonal_cycle_index_2bp_summary <- seasonal_cycle_index_2bp %>%
  summarise(
    
    bp1_min  = min(bp1, na.rm = TRUE),
    bp1_max  = max(bp1, na.rm = TRUE),
    bp1_mean = mean(bp1, na.rm = TRUE),
    bp1_sd   = sd(bp1, na.rm = TRUE),
    
    bp2_min  = min(bp2, na.rm = TRUE),
    bp2_max  = max(bp2, na.rm = TRUE),
    bp2_mean = mean(bp2, na.rm = TRUE),
    bp2_sd   = sd(bp2, na.rm = TRUE),
    
    td_min   = min(transition_duration, na.rm = TRUE),
    td_max   = max(transition_duration, na.rm = TRUE),
    td_mean  = mean(transition_duration, na.rm = TRUE),
    td_sd    = sd(transition_duration, na.rm = TRUE)
  ) %>%
  mutate(across(everything(), ~ round(.x, 2)))

seasonal_cycle_index_2bp_summary

seasonal_cycle_index_fa_2bp<-read.csv("Green_sahara_collapse/Outputs/Stress/vi2/veg_by_seasonal_cycle_index_2bp_full_area_summary.csv")
head(seasonal_cycle_index_fa_2bp)
seasonal_cycle_index_fa_2bp <- seasonal_cycle_index_fa_2bp %>%
  mutate(breakpoint = c("bp1", "bp2")) %>%
  pivot_wider(names_from = breakpoint, values_from = time_bp) %>%
  mutate(transition_duration = bp1 - bp2) %>%
  ungroup()
seasonal_cycle_index_fa_2bp

######### Precipitation
######### Up to 1 bp
precip_1bp<-read.csv("Green_sahara_collapse/Outputs/Stress/vp1/all_grids_veg_by_precip_1bp_summary.csv")
head(precip_1bp)

# Count number of bps for each grid cell
bp_counts <- precip_1bp %>%
  group_by(grid_id) %>%
  summarise(
    n_breakpoints = n(),
    .groups = "drop"
  )

# Add missing grid cells (those with 0 breakpoints)
bp_counts_full <- tibble(grid_id = all_grid_ids) %>%
  left_join(bp_counts, by = "grid_id") %>%
  mutate(
    n_breakpoints = ifelse(
      is.na(n_breakpoints),
      0,
      n_breakpoints
    )
  )

# Summary table
bp_summary <- bp_counts_full %>%
  count(n_breakpoints) %>%
  arrange(n_breakpoints)

bp_summary

precip_1bp_summary<-precip_1bp %>%
  summarise(bp_min=min(time_bp),
            bp_max=max(time_bp),
            bp_mean=mean(time_bp),
            bp_sd= sd(time_bp))
precip_1bp_summary

precip_fa_1bp<-read.csv("Green_sahara_collapse/Outputs/Stress/vp1/veg_by_precip_1bp_full_area_summary.csv")
head(precip_fa_1bp)

#########
# Up to 2 bps
precip_2bp<-read.csv("Green_sahara_collapse/Outputs/Stress/vp2/all_grids_veg_by_precip_2bp_summary.csv")
head(precip_2bp)

# Count number of bps for each grid cell
bp_counts <- precip_2bp %>%
  group_by(grid_id) %>%
  summarise(
    n_breakpoints = n(),
    .groups = "drop"
  )

# Add missing grid cells (those with 0 breakpoints)
bp_counts_full <- tibble(grid_id = all_grid_ids) %>%
  left_join(bp_counts, by = "grid_id") %>%
  mutate(
    n_breakpoints = ifelse(
      is.na(n_breakpoints),
      0,
      n_breakpoints
    )
  )

# Summary table
bp_summary <- bp_counts_full %>%
  count(n_breakpoints) %>%
  arrange(n_breakpoints)

bp_summary

precip_2bp <- precip_2bp %>%
  group_by(grid_id) %>%
  
  # dynamically label rows
  mutate(breakpoint = paste0("bp", row_number())) %>%
  
  pivot_wider(
    names_from = breakpoint,
    values_from = time_bp
  ) %>%
  
  mutate(
    transition_duration = bp1 - bp2
  ) %>%
  
  ungroup()

precip_2bp_summary <- precip_2bp %>%
  summarise(
    
    bp1_min  = min(bp1, na.rm = TRUE),
    bp1_max  = max(bp1, na.rm = TRUE),
    bp1_mean = mean(bp1, na.rm = TRUE),
    bp1_sd   = sd(bp1, na.rm = TRUE),
    
    bp2_min  = min(bp2, na.rm = TRUE),
    bp2_max  = max(bp2, na.rm = TRUE),
    bp2_mean = mean(bp2, na.rm = TRUE),
    bp2_sd   = sd(bp2, na.rm = TRUE),
    
    td_min   = min(transition_duration, na.rm = TRUE),
    td_max   = max(transition_duration, na.rm = TRUE),
    td_mean  = mean(transition_duration, na.rm = TRUE),
    td_sd    = sd(transition_duration, na.rm = TRUE)
  )

precip_2bp_summary

precip_fa_2bp<-read.csv("Green_sahara_collapse/Outputs/Stress/vp2/veg_by_precip_2bp_full_area_summary.csv")
head(precip_fa_2bp)
precip_fa_2bp <- precip_fa_2bp %>%
  mutate(breakpoint = c("bp1", "bp2")) %>%
  pivot_wider(names_from = breakpoint, values_from = time_bp) %>%
  mutate(transition_duration = bp1 - bp2) %>%
  ungroup()
precip_fa_2bp

######### Temperature
######### Up to 1 bp
temp_1bp<-read.csv("Green_sahara_collapse/Outputs/Stress/vt1/all_grids_veg_by_temp_1bp_summary.csv")
head(temp_1bp)

# Count number of bps for each grid cell
bp_counts <- temp_1bp %>%
  group_by(grid_id) %>%
  summarise(
    n_breakpoints = n(),
    .groups = "drop"
  )

# Add missing grid cells (those with 0 breakpoints)
bp_counts_full <- tibble(grid_id = all_grid_ids) %>%
  left_join(bp_counts, by = "grid_id") %>%
  mutate(
    n_breakpoints = ifelse(
      is.na(n_breakpoints),
      0,
      n_breakpoints
    )
  )

# Summary table
bp_summary <- bp_counts_full %>%
  count(n_breakpoints) %>%
  arrange(n_breakpoints)

bp_summary

temp_1bp_summary<-temp_1bp %>%
  summarise(bp_min=min(time_bp),
            bp_max=max(time_bp),
            bp_mean=mean(time_bp),
            bp_sd= sd(time_bp))
temp_1bp_summary

temp_fa_1bp<-read.csv("Green_sahara_collapse/Outputs/Stress/vt1/veg_by_temp_1bp_full_area_summary.csv")
head(temp_fa_1bp)

#########
# Up to 2 bps
temp_2bp<-read.csv("Green_sahara_collapse/Outputs/Stress/vt2/all_grids_veg_by_temp_2bp_summary.csv")
head(temp_2bp)

# Count number of bps for each grid cell
bp_counts <- temp_2bp %>%
  group_by(grid_id) %>%
  summarise(
    n_breakpoints = n(),
    .groups = "drop"
  )

# Add missing grid cells (those with 0 breakpoints)
bp_counts_full <- tibble(grid_id = all_grid_ids) %>%
  left_join(bp_counts, by = "grid_id") %>%
  mutate(
    n_breakpoints = ifelse(
      is.na(n_breakpoints),
      0,
      n_breakpoints
    )
  )

# Summary table
bp_summary <- bp_counts_full %>%
  count(n_breakpoints) %>%
  arrange(n_breakpoints)

bp_summary

temp_2bp <- temp_2bp %>%
  group_by(grid_id) %>%
  
  # dynamically label rows
  mutate(breakpoint = paste0("bp", row_number())) %>%
  
  pivot_wider(
    names_from = breakpoint,
    values_from = time_bp
  ) %>%
  
  mutate(
    transition_duration = bp1 - bp2
  ) %>%
  
  ungroup()

temp_2bp_summary <- temp_2bp %>%
  summarise(
    bp1_min  = min(bp1, na.rm = TRUE),
    bp1_max  = max(bp1, na.rm = TRUE),
    bp1_mean = mean(bp1, na.rm = TRUE),
    bp1_sd   = sd(bp1, na.rm = TRUE),
    
    bp2_min  = min(bp2, na.rm = TRUE),
    bp2_max  = max(bp2, na.rm = TRUE),
    bp2_mean = mean(bp2, na.rm = TRUE),
    bp2_sd   = sd(bp2, na.rm = TRUE),
    
    td_min   = min(transition_duration, na.rm = TRUE),
    td_max   = max(transition_duration, na.rm = TRUE),
    td_mean  = mean(transition_duration, na.rm = TRUE),
    td_sd    = sd(transition_duration, na.rm = TRUE)
  ) %>%
  mutate(across(everything(), ~ round(.x, 2)))

temp_2bp_summary

temp_2bp_summary <- temp_2bp %>%
  summarise(
    
    bp1_min  = min(bp1, na.rm = TRUE),
    bp1_max  = max(bp1, na.rm = TRUE),
    bp1_mean = mean(bp1, na.rm = TRUE),
    bp1_sd   = sd(bp1, na.rm = TRUE),
    
    bp2_min  = min(bp2, na.rm = TRUE),
    bp2_max  = max(bp2, na.rm = TRUE),
    bp2_mean = mean(bp2, na.rm = TRUE),
    bp2_sd   = sd(bp2, na.rm = TRUE),
    
    td_min   = min(transition_duration, na.rm = TRUE),
    td_max   = max(transition_duration, na.rm = TRUE),
    td_mean  = mean(transition_duration, na.rm = TRUE),
    td_sd    = sd(transition_duration, na.rm = TRUE)
  )

temp_2bp_summary

temp_fa_2bp<-read.csv("Green_sahara_collapse/Outputs/Stress/vt2/veg_by_temp_2bp_full_area_summary.csv")
head(temp_fa_2bp)
temp_fa_2bp <- temp_fa_2bp %>%
  mutate(breakpoint = c("bp1", "bp2")) %>%
  pivot_wider(names_from = breakpoint, values_from = time_bp) %>%
  mutate(transition_duration = bp1 - bp2) %>%
  ungroup()
temp_fa_2bp

#######################
# Hysteresis loops summary stats
seasonal_cycle_index_hyst<-read.csv("Green_sahara_collapse/Outputs/Hysteresis loops/vi2/hysteresis_area_vi2.csv")
head(seasonal_cycle_index_hyst)
seasonal_cycle_index_hyst_summary<-seasonal_cycle_index_hyst %>% 
  summarise(hyst_min=min(area),
            hyst_max=max(area),
            hyst_mean=mean(area),
            hyst_sd= sd(area))
seasonal_cycle_index_hyst_summary

seasonal_cycle_index_fa_hyst<-read.csv("Green_sahara_collapse/Outputs/Hysteresis loops/vi2/full_area_hysteresis_vi2.csv")
head(seasonal_cycle_index_fa_hyst)

temp_hyst<-read.csv("Green_sahara_collapse/Outputs/Hysteresis loops/vt2/hysteresis_area_vt2.csv")
head(temp_hyst)
temp_hyst_summary<-temp_hyst %>% 
  summarise(temp_min=min(area),
            temp_max=max(area),
            temp_mean=mean(area),
            temp_sd= sd(area))
temp_hyst_summary

temp_fa_hyst<-read.csv("Green_sahara_collapse/Outputs/Hysteresis loops/vt2/full_area_hysteresis_vt2.csv")
head(temp_fa_hyst)

precip_hyst<-read.csv("Green_sahara_collapse/Outputs/Hysteresis loops/vp2/hysteresis_area_vp2.csv")
head(precip_hyst)
precip_hyst_summary<-precip_hyst %>% 
  summarise(precip_min=min(area),
            precip_max=max(area),
            precip_mean=mean(area),
            precip_sd= sd(area))
precip_hyst_summary

precip_fa_hyst<-read.csv("Green_sahara_collapse/Outputs/Hysteresis loops/vp2/full_area_hysteresis_vp2.csv")
head(precip_fa_hyst)

################################################################################
# Figure out which grid cells are in each cs score group for the three na methods in veg all
# Load aligned significant CS scores

land_grid_cells <- c(4, 5, 6, 7, 10, 11, 12, 13, 14, 17, 18, 19,
                     20, 21, 23, 24, 25, 26, 27, 28, 30,
                     31, 32, 33, 34, 35)

cs_aligned <- read.csv(
  "Green_sahara_collapse/Outputs/Multivariate Morans/cs_scores_significant_aligned_final.csv"
)
head(cs_aligned)

# Filter to veg_all only
veg_all_cs <- cs_aligned %>%
  filter(var_set == "veg_all",
         axis=="cs1")

# Assign groups based on sign
veg_all_groups <- veg_all_cs %>%
  mutate(
    group = case_when(
      cs_value > 0 ~ "Group 1 (positive)",
      cs_value < 0 ~ "Group 2 (negative)",
      TRUE ~ "Zero"
    )
  )

# Summarise grid_ids in each group
group_membership <- veg_all_groups %>%
  group_by(na_method, axis, group) %>%
  summarise(
    n_grid_cells = n(),
    grid_ids = paste(sort(unique(grid_id)), collapse = ", "),
    .groups = "drop"
  ) %>%
  arrange(axis, na_method, group)

group_membership

#####################################################################
#####################################################################
# Find group consensus (CS1) - only using significant scores
# take mean aligned cs scores across the three NA treatments and variable subsets
# then look at differences between the individual tipping variables in both groups

# Read aligned CS scores
cs_aligned <- read.csv(
  "Green_sahara_collapse/Outputs/Multivariate Morans/cs_scores_significant_aligned_final.csv"
)

# Consensus grouping for veg_all
veg_consensus <- cs_aligned %>%
  
  filter(
    axis == "cs1"
  ) %>%
  
  group_by(grid_id) %>%
  
  summarise(
    mean_cs = mean(cs_value, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  
  mutate(
    group = case_when(
      mean_cs > 0 ~ "Group 1",
      mean_cs < 0 ~ "Group 2",
      TRUE ~ "Neutral"
    )
  )

veg_consensus

veg_consensus %>%
  arrange(desc(mean_cs))%>%
  print(n=26)

veg_consensus %>%
  group_by(group) %>%
  summarise(
    n_grid_cells = n(),
    grid_ids = paste(sort(grid_id), collapse = ", "),
    .groups = "drop"
  )

######
# Now compare tipping variables between groups
time_1bp<-read.csv("Green_sahara_collapse/Outputs/Time/veg1/all_grids_veg_by_time_1bp_summary.csv")
head(time_1bp)
time_1bp_summary<-time_1bp %>%
  summarise(bp_min=min(time_bp),
            bp_max=max(time_bp),
            bp_mean=mean(time_bp),
            bp_sd= sd(time_bp))
time_1bp_summary

time_1bp<-read.csv("Green_sahara_collapse/Outputs/Time/veg1/all_grids_veg_by_time_1bp_summary.csv")
time_2bp<-read.csv("Green_sahara_collapse/Outputs/Time/veg2/all_grids_veg_by_time_2bp_summary.csv")
time_2bp <- time_2bp %>%
  group_by(grid_id) %>%
  arrange(desc(time_bp), .by_group = TRUE) %>%
  
  # dynamically label rows
  mutate(breakpoint = paste0("bp", row_number())) %>%
  
  pivot_wider(
    names_from = breakpoint,
    values_from = time_bp
  ) %>%
  
  mutate(
    transition_duration = bp1 - bp2
  ) %>%
  
  ungroup()
head(time_2bp)

# Consensus CS groups
veg_consensus <- cs_aligned %>%
  
  filter(
    axis == "cs1"
  ) %>%
  
  group_by(grid_id) %>%
  
  summarise(
    mean_cs = mean(cs_value, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  
  mutate(
    group = case_when(
      mean_cs > 0 ~ "South",
      mean_cs < 0 ~ "North",
      TRUE ~ "Neutral"
    )
  )

# Visualize grouping
# Join group membership onto spatial dataframe
map_df <- df_coords %>%
  left_join(
    veg_consensus,
    by = "grid_id"
  )

# Filter df to only include land grid cells
map_df <- map_df %>%
  dplyr::filter(grid_id %in% land_grid_cells)

# Plot map
p<-ggplot(map_df, aes(x = lon, y = lat, fill = group)) +
  geom_tile() +
  coord_fixed() +
  scale_fill_manual(
    values = c(
      "South" = "#B088FF",
      "North" = "#FF8B6C"
    )
  ) +
  labs(
    fill = "Group",
    x = "Longitude",
    y = "Latitude"
  ) +
  theme_minimal(base_size = 18)
p
ggsave("Green_sahara_collapse/Outputs/Report plots/Cs1_northern_southern_map.png",
       p,
       width = 12,
       height = 10,
       dpi = 2000
)

# Per-unit-time, 1 bp
time_1bp_groups <- time_1bp %>%
  left_join(
    veg_consensus %>%
      dplyr::select(grid_id, group),
    by = "grid_id"
  )

# Summary statistics
time_1bp_summary <- time_1bp_groups %>%
  group_by(group) %>%
  summarise(
    n = n(),
    
    mean_time_bp = mean(time_bp, na.rm = TRUE),
    sd_time_bp   = sd(time_bp, na.rm = TRUE),
    
    min_time_bp  = min(time_bp, na.rm = TRUE),
    max_time_bp  = max(time_bp, na.rm = TRUE),
    
    .groups = "drop"
  )

time_1bp_summary

# Summary statistics
time_2bp_no_groups_summary <- time_2bp %>%
  summarise(
    n = n(),
    
    min_bp1 = min(bp1, na.rm = TRUE),
    max_bp1   = max(bp1, na.rm = TRUE),
    
    min_bp2 = min(bp2, na.rm = TRUE),
    max_bp2   = max(bp2, na.rm = TRUE),
    
    min_transition_duration =
      min(transition_duration, na.rm = TRUE),
    
    max_transition_duration =
      max(transition_duration, na.rm = TRUE),
    
    .groups = "drop"
  )

time_2bp_no_groups_summary

# Per-unit_time, 2 bps
time_2bp_groups <- time_2bp %>%
  left_join(
    veg_consensus %>%
      dplyr::select(grid_id, group),
    by = "grid_id"
  )

# Summary statistics
time_2bp_summary <- time_2bp_groups %>%
  group_by(group) %>%
  summarise(
    n = n(),
    
    mean_bp1 = mean(bp1, na.rm = TRUE),
    sd_bp1   = sd(bp1, na.rm = TRUE),
    min_bp1 = min(bp1, na.rm = TRUE),
    max_bp1 = max(bp1, na.rm = TRUE),
    
    mean_bp2 = mean(bp2, na.rm = TRUE),
    sd_bp2   = sd(bp2, na.rm = TRUE),
    min_bp2 = min(bp2, na.rm = TRUE),
    max_bp2 = max(bp2, na.rm = TRUE),
    
    mean_transition_duration =
    mean(transition_duration, na.rm = TRUE),
    
    sd_transition_duration =
    sd(transition_duration, na.rm = TRUE),
    
    min_transition_duration =
    min(transition_duration, na.rm = TRUE),
    
    max_transition_duration =
    max(transition_duration, na.rm = TRUE),
    
    .groups = "drop"
  )

time_2bp_summary

# Significance tests
t.test(bp1 ~ group, data = time_2bp_groups)

t.test(bp2 ~ group, data = time_2bp_groups)

t.test(
  transition_duration ~ group,
  data = time_2bp_groups
)

t.test(
  time_bp ~ group,
  data = time_1bp_groups
)

################
# Per-unit-stress
######### Insolation seasonal cycle index
######### Up to 1 bp
seasonal_cycle_index_1bp<-read.csv("Green_sahara_collapse/Outputs/Stress/vi1/all_grids_veg_by_seasonal_cycle_index_1bp_summary.csv")
head(seasonal_cycle_index_1bp)

seasonal_cycle_index_1bp_groups <- seasonal_cycle_index_1bp %>%
  left_join(
    veg_consensus %>%
      dplyr::select(grid_id, group),
    by = "grid_id"
  )

# Summary statistics
seasonal_cycle_index_1bp_groups_summary <- seasonal_cycle_index_1bp_groups %>%
  group_by(group) %>%
  summarise(
    n = n(),
    
    mean_time_bp = mean(time_bp, na.rm = TRUE),
    sd_time_bp   = sd(time_bp, na.rm = TRUE),
    
    min_time_bp  = min(time_bp, na.rm = TRUE),
    max_time_bp  = max(time_bp, na.rm = TRUE),
    
    .groups = "drop"
  )

seasonal_cycle_index_1bp_groups_summary

t.test(time_bp ~ group, data = seasonal_cycle_index_1bp_groups)

#########
# Up to 2 bps
seasonal_cycle_index_2bp<-read.csv("Green_sahara_collapse/Outputs/Stress/vi2/all_grids_veg_by_seasonal_cycle_index_2bp_summary.csv")
head(seasonal_cycle_index_2bp)

seasonal_cycle_index_2bp <- seasonal_cycle_index_2bp %>%
  group_by(grid_id) %>%
  
  # dynamically label rows
  mutate(breakpoint = paste0("bp", row_number())) %>%
  
  pivot_wider(
    names_from = breakpoint,
    values_from = time_bp
  ) %>%
  
  mutate(
    transition_duration = bp1 - bp2
  ) %>%
  
  ungroup()
print(seasonal_cycle_index_2bp, n=26)

seasonal_cycle_index_2bp_groups <- seasonal_cycle_index_2bp %>%
  left_join(
    veg_consensus %>%
      dplyr::select(grid_id, group),
    by = "grid_id"
  )

# Summary statistics
seasonal_cycle_index_2bp_summary <- seasonal_cycle_index_2bp_groups %>%
  group_by(group) %>%
  summarise(
    n = n(),
    
    mean_bp1 = mean(bp1, na.rm = TRUE),
    sd_bp1   = sd(bp1, na.rm = TRUE),
    min_bp1   = min(bp1, na.rm = TRUE),
    max_bp1   = max(bp1, na.rm = TRUE),
    
    mean_bp2 = mean(bp2, na.rm = TRUE),
    sd_bp2   = sd(bp2, na.rm = TRUE),
    min_bp2   = min(bp2, na.rm = TRUE),
    max_bp2   = max(bp2, na.rm = TRUE),
    
    mean_transition_duration =
    mean(transition_duration, na.rm = TRUE),
    
    sd_transition_duration =
    sd(transition_duration, na.rm = TRUE),
    
    min_transition_duration =
    min(transition_duration, na.rm = TRUE),
    
    max_transition_duration =
    max(transition_duration, na.rm = TRUE),
    
    .groups = "drop"
  )

seasonal_cycle_index_2bp_summary

t.test(bp1 ~ group, data = seasonal_cycle_index_2bp_groups)

t.test(bp2 ~ group, data = seasonal_cycle_index_2bp_groups)

t.test(transition_duration ~ group, data = seasonal_cycle_index_2bp_groups)

######### Precipitation
######### Up to 1 bp
precip_1bp<-read.csv("Green_sahara_collapse/Outputs/Stress/vp1/all_grids_veg_by_precip_1bp_summary.csv")
head(precip_1bp)

precip_1bp_groups <- precip_1bp %>%
  left_join(
    veg_consensus %>%
      dplyr::select(grid_id, group),
    by = "grid_id"
  )

# Summary statistics
precip_1bp_groups_summary <- precip_1bp_groups %>%
  group_by(group) %>%
  summarise(
    n = n(),
    
    mean_time_bp = mean(time_bp, na.rm = TRUE),
    sd_time_bp   = sd(time_bp, na.rm = TRUE),
    
    min_time_bp  = min(time_bp, na.rm = TRUE),
    max_time_bp  = max(time_bp, na.rm = TRUE),
    
    .groups = "drop"
  )

precip_1bp_groups_summary

t.test(time_bp ~ group, data = precip_1bp_groups)

#########
# Up to 2 bps
precip_2bp<-read.csv("Green_sahara_collapse/Outputs/Stress/vp2/all_grids_veg_by_precip_2bp_summary.csv")
head(precip_2bp)

precip_2bp <- precip_2bp %>%
  group_by(grid_id) %>%
  
  # dynamically label rows
  mutate(breakpoint = paste0("bp", row_number())) %>%
  
  pivot_wider(
    names_from = breakpoint,
    values_from = time_bp
  ) %>%
  
  mutate(
    transition_duration = bp1 - bp2
  ) %>%
  
  ungroup()
print(precip_2bp, n=26)

precip_2bp_groups <- precip_2bp %>%
  left_join(
    veg_consensus %>%
      dplyr::select(grid_id, group),
    by = "grid_id"
  )

# Summary statistics
precip_2bp_summary <- precip_2bp_groups %>%
  group_by(group) %>%
  summarise(
    n = n(),
    
    mean_bp1 = mean(bp1, na.rm = TRUE),
    sd_bp1   = sd(bp1, na.rm = TRUE),
    min_bp1   = min(bp1, na.rm = TRUE),
    max_bp1   = max(bp1, na.rm = TRUE),
    
    mean_bp2 = mean(bp2, na.rm = TRUE),
    sd_bp2   = sd(bp2, na.rm = TRUE),
    min_bp2   = min(bp2, na.rm = TRUE),
    max_bp2   = max(bp2, na.rm = TRUE),
    
    mean_transition_duration =
    mean(transition_duration, na.rm = TRUE),
    
    sd_transition_duration =
    sd(transition_duration, na.rm = TRUE),
    
    min_transition_duration =
    min(transition_duration, na.rm = TRUE),
    
    max_transition_duration =
    max(transition_duration, na.rm = TRUE),
    
    .groups = "drop"
  )

precip_2bp_summary

t.test(bp1 ~ group, data = precip_2bp_groups)

t.test(bp2 ~ group, data = precip_2bp_groups)

t.test(transition_duration ~ group, data = precip_2bp_groups)

######### Temperature
######### Up to 1 bp
temp_1bp<-read.csv("Green_sahara_collapse/Outputs/Stress/vt1/all_grids_veg_by_temp_1bp_summary.csv")
head(temp_1bp)

temp_1bp_groups <- temp_1bp %>%
  left_join(
    veg_consensus %>%
      dplyr::select(grid_id, group),
    by = "grid_id"
  )

# Summary statistics
temp_1bp_groups_summary <- temp_1bp_groups %>%
  group_by(group) %>%
  summarise(
    n = n(),
    
    mean_time_bp = mean(time_bp, na.rm = TRUE),
    sd_time_bp   = sd(time_bp, na.rm = TRUE),
    
    min_time_bp  = min(time_bp, na.rm = TRUE),
    max_time_bp  = max(time_bp, na.rm = TRUE),
    
    .groups = "drop"
  )

temp_1bp_groups_summary

t.test(time_bp ~ group, data = temp_1bp_groups)

#########
# Up to 2 bps
temp_2bp<-read.csv("Green_sahara_collapse/Outputs/Stress/vt2/all_grids_veg_by_temp_2bp_summary.csv")
head(temp_2bp)

temp_2bp <- temp_2bp %>%
  group_by(grid_id) %>%
  
  # dynamically label rows
  mutate(breakpoint = paste0("bp", row_number())) %>%
  
  pivot_wider(
    names_from = breakpoint,
    values_from = time_bp
  ) %>%
  
  mutate(
    transition_duration = bp1 - bp2
  ) %>%
  
  ungroup()
temp_2bp

temp_2bp_groups <- temp_2bp %>%
  left_join(
    veg_consensus %>%
      dplyr::select(grid_id, group),
    by = "grid_id"
  )

# Summary statistics
temp_2bp_summary <- temp_2bp_groups %>%
  group_by(group) %>%
  summarise(
    n = n(),
    
    mean_bp1 = mean(bp1, na.rm = TRUE),
    sd_bp1   = sd(bp1, na.rm = TRUE),
    min_bp1   = min(bp1, na.rm = TRUE),
    max_bp1   = max(bp1, na.rm = TRUE),
    
    mean_bp2 = mean(bp2, na.rm = TRUE),
    sd_bp2   = sd(bp2, na.rm = TRUE),
    min_bp2   = min(bp2, na.rm = TRUE),
    max_bp2   = max(bp2, na.rm = TRUE),
    
    mean_transition_duration =
    mean(transition_duration, na.rm = TRUE),
    
    sd_transition_duration =
    sd(transition_duration, na.rm = TRUE),
    
    min_transition_duration =
    min(transition_duration, na.rm = TRUE),
    
    max_transition_duration =
    max(transition_duration, na.rm = TRUE),
    
    .groups = "drop"
  )

temp_2bp_summary

t.test(bp1 ~ group, data = temp_2bp_groups)

t.test(bp2 ~ group, data = temp_2bp_groups)

t.test(transition_duration ~ group, data = temp_2bp_groups)

#######################
# Hysteresis loops summary stats
seasonal_cycle_index_hyst<-read.csv("Green_sahara_collapse/Outputs/Hysteresis loops/vi2/hysteresis_area_vi2.csv")
head(seasonal_cycle_index_hyst)

seasonal_cycle_index_hyst_groups <- seasonal_cycle_index_hyst %>%
  left_join(
    veg_consensus %>%
      dplyr::select(grid_id, group),
    by = "grid_id"
  )

# Summary statistics
seasonal_cycle_index_hyst_groups_summary <- seasonal_cycle_index_hyst_groups %>%
  group_by(group) %>%
  summarise(
    n = n(),
    
    mean_time_bp = mean(area, na.rm = TRUE),
    sd_time_bp   = sd(area, na.rm = TRUE),
    
    min_time_bp  = min(area, na.rm = TRUE),
    max_time_bp  = max(area, na.rm = TRUE),
    
    .groups = "drop"
  )

seasonal_cycle_index_hyst_groups_summary

t.test(area ~ group, data = seasonal_cycle_index_hyst_groups)

temp_hyst<-read.csv("Green_sahara_collapse/Outputs/Hysteresis loops/vt2/hysteresis_area_vt2.csv")
head(temp_hyst)

temp_hyst_groups <- temp_hyst %>%
  left_join(
    veg_consensus %>%
      dplyr::select(grid_id, group),
    by = "grid_id"
  )

# Summary statistics
temp_hyst_groups_summary <- temp_hyst_groups %>%
  group_by(group) %>%
  summarise(
    n = n(),
    
    mean_time_bp = mean(area, na.rm = TRUE),
    sd_time_bp   = sd(area, na.rm = TRUE),
    
    min_time_bp  = min(area, na.rm = TRUE),
    max_time_bp  = max(area, na.rm = TRUE),
    
    .groups = "drop"
  )

temp_hyst_groups_summary

t.test(area ~ group, data = temp_hyst_groups)

precip_hyst<-read.csv("Green_sahara_collapse/Outputs/Hysteresis loops/vp2/hysteresis_area_vp2.csv")
head(precip_hyst)

precip_hyst_groups <- precip_hyst %>%
  left_join(
    veg_consensus %>%
      dplyr::select(grid_id, group),
    by = "grid_id"
  )

# Summary statistics
precip_hyst_groups_summary <- precip_hyst_groups %>%
  group_by(group) %>%
  summarise(
    n = n(),
    
    mean_time_bp = mean(area, na.rm = TRUE),
    sd_time_bp   = sd(area, na.rm = TRUE),
    
    min_time_bp  = min(area, na.rm = TRUE),
    max_time_bp  = max(area, na.rm = TRUE),
    
    .groups = "drop"
  )

precip_hyst_groups_summary

t.test(area ~ group, data = precip_hyst_groups)

#####################################################################
# Find group consensus (CS2) - only using significant scores
# take mean aligned cs scores across the three NA treatments and variable subsets
# then look at differences between the individual tipping variables in both groups

# Read aligned CS scores
cs_aligned <- read.csv(
  "Green_sahara_collapse/Outputs/Multivariate Morans/cs_scores_significant_aligned_final.csv"
)

# Consensus grouping for veg_all
veg_consensus_2 <- cs_aligned %>%
  
  filter(
    axis == "cs2"
  ) %>%
  
  group_by(grid_id) %>%
  
  summarise(
    mean_cs = mean(cs_value, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  
  mutate(
    group = case_when(
      mean_cs > 0 ~ "Group 1",
      mean_cs < 0 ~ "Group 2",
      TRUE ~ "Neutral"
    )
  )

veg_consensus_2

veg_consensus_2 %>%
  arrange(desc(mean_cs))%>%
  print(n=26)

veg_consensus_2 %>%
  group_by(group) %>%
  summarise(
    n_grid_cells = n(),
    grid_ids = paste(sort(grid_id), collapse = ", "),
    .groups = "drop"
  )

######
# Now compare tipping variables between groups
time_1bp<-read.csv("Green_sahara_collapse/Outputs/Time/veg1/all_grids_veg_by_time_1bp_summary.csv")
head(time_1bp)
time_2bp<-read.csv("Green_sahara_collapse/Outputs/Time/veg2/all_grids_veg_by_time_2bp_summary.csv")
time_2bp <- time_2bp %>%
  group_by(grid_id) %>%
  arrange(desc(time_bp), .by_group = TRUE) %>%
  
  # dynamically label rows
  mutate(breakpoint = paste0("bp", row_number())) %>%
  
  pivot_wider(
    names_from = breakpoint,
    values_from = time_bp
  ) %>%
  
  mutate(
    transition_duration = bp1 - bp2
  ) %>%
  
  ungroup()
head(time_2bp)

# Consensus CS groups
veg_consensus_2 <- cs_aligned %>%
  
  filter(
    axis == "cs2"
  ) %>%
  
  group_by(grid_id) %>%
  
  summarise(
    mean_cs = mean(cs_value, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  
  mutate(
    group = case_when(
      mean_cs > 0 ~ "Border",
      mean_cs < 0 ~ "Central",
      TRUE ~ "Neutral"
    )
  )
print(veg_consensus_2, n=26)

# Visualize grouping
# Join group membership onto spatial dataframe
map_df <- df_coords %>%
  left_join(
    veg_consensus_2,
    by = "grid_id"
  )

# Filter df to only include land grid cells
map_df <- map_df %>%
  dplyr::filter(grid_id %in% land_grid_cells)

# Plot map
p<-ggplot(map_df, aes(x = lon, y = lat, fill = group)) +
  geom_tile() +
  coord_fixed() +
  scale_fill_manual(
    values = c(
      "Central"= "#FF8B6C",
      "Border" = "#B088FF"
    )
  ) +
  labs(
    fill = "Group",
    x = "Longitude",
    y = "Latitude"
  ) +
  theme_minimal(base_size = 18)
p
ggsave("Green_sahara_collapse/Outputs/Report plots/Cs2_border_central_map.png",
       p,
       width = 12,
       height = 10,
       dpi = 1500
)

veg_consensus_2 %>%
  group_by(group) %>%
  summarise(
    n_grid_cells = n(),
    grid_ids = paste(sort(grid_id), collapse = ", "),
    .groups = "drop"
  )

# Per-unit-time, 1 bp
time_1bp_groups <- time_1bp %>%
  left_join(
    veg_consensus_2 %>%
      dplyr::select(grid_id, group),
    by = "grid_id"
  )

# Summary statistics
time_1bp_summary <- time_1bp_groups %>%
  group_by(group) %>%
  summarise(
    n = n(),
    
    mean_time_bp = mean(time_bp, na.rm = TRUE),
    sd_time_bp   = sd(time_bp, na.rm = TRUE),
    
    min_time_bp  = min(time_bp, na.rm = TRUE),
    max_time_bp  = max(time_bp, na.rm = TRUE),
    
    .groups = "drop"
  )

time_1bp_summary

# Per-unit_time, 2 bps
time_2bp_groups <- time_2bp %>%
  left_join(
    veg_consensus_2 %>%
      dplyr::select(grid_id, group),
    by = "grid_id"
  )

# Summary statistics
time_2bp_summary <- time_2bp_groups %>%
  group_by(group) %>%
  summarise(
    n = n(),
    
    mean_bp1 = mean(bp1, na.rm = TRUE),
    sd_bp1   = sd(bp1, na.rm = TRUE),
    min_bp1   = min(bp1, na.rm = TRUE),
    max_bp1   = max(bp1, na.rm = TRUE),
    
    mean_bp2 = mean(bp2, na.rm = TRUE),
    sd_bp2   = sd(bp2, na.rm = TRUE),
    min_bp2   = min(bp2, na.rm = TRUE),
    max_bp2   = max(bp2, na.rm = TRUE),
    
    mean_transition_duration =
      mean(transition_duration, na.rm = TRUE),
    
    sd_transition_duration =
      sd(transition_duration, na.rm = TRUE),
    
    min_transition_duration =
      min(transition_duration, na.rm = TRUE),
    
    max_transition_duration =
      max(transition_duration, na.rm = TRUE),
    
    .groups = "drop"
  )

time_2bp_summary

# Significance tests
t.test(bp1 ~ group, data = time_2bp_groups)

t.test(bp2 ~ group, data = time_2bp_groups)

t.test(
  transition_duration ~ group,
  data = time_2bp_groups
)

t.test(
  time_bp ~ group,
  data = time_1bp_groups
)

################
# Per-unit-stress
######### Insolation seasonal cycle index
######### Up to 1 bp
seasonal_cycle_index_1bp<-read.csv("Green_sahara_collapse/Outputs/Stress/vi1/all_grids_veg_by_seasonal_cycle_index_1bp_summary.csv")
head(seasonal_cycle_index_1bp)

seasonal_cycle_index_1bp_groups <- seasonal_cycle_index_1bp %>%
  left_join(
    veg_consensus_2 %>%
      dplyr::select(grid_id, group),
    by = "grid_id"
  )

# Summary statistics
seasonal_cycle_index_1bp_groups_summary <- seasonal_cycle_index_1bp_groups %>%
  group_by(group) %>%
  summarise(
    n = n(),
    
    mean_time_bp = mean(time_bp, na.rm = TRUE),
    sd_time_bp   = sd(time_bp, na.rm = TRUE),
    
    min_time_bp  = min(time_bp, na.rm = TRUE),
    max_time_bp  = max(time_bp, na.rm = TRUE),
    
    .groups = "drop"
  )

seasonal_cycle_index_1bp_groups_summary

t.test(time_bp ~ group, data = seasonal_cycle_index_1bp_groups)

#########
# Up to 2 bps
seasonal_cycle_index_2bp<-read.csv("Green_sahara_collapse/Outputs/Stress/vi2/all_grids_veg_by_seasonal_cycle_index_2bp_summary.csv")
head(seasonal_cycle_index_2bp)

seasonal_cycle_index_2bp <- seasonal_cycle_index_2bp %>%
  group_by(grid_id) %>%
  
  # dynamically label rows
  mutate(breakpoint = paste0("bp", row_number())) %>%
  
  pivot_wider(
    names_from = breakpoint,
    values_from = time_bp
  ) %>%
  
  mutate(
    transition_duration = bp1 - bp2
  ) %>%
  
  ungroup()
print(seasonal_cycle_index_2bp, n=26)

seasonal_cycle_index_2bp_groups <- seasonal_cycle_index_2bp %>%
  left_join(
    veg_consensus_2 %>%
      dplyr::select(grid_id, group),
    by = "grid_id"
  )

# Summary statistics
seasonal_cycle_index_2bp_summary <- seasonal_cycle_index_2bp_groups %>%
  group_by(group) %>%
  summarise(
    n = n(),
    
    mean_bp1 = mean(bp1, na.rm = TRUE),
    sd_bp1   = sd(bp1, na.rm = TRUE),
    min_bp1   = min(bp1, na.rm = TRUE),
    max_bp1   = max(bp1, na.rm = TRUE),
    
    mean_bp2 = mean(bp2, na.rm = TRUE),
    sd_bp2   = sd(bp2, na.rm = TRUE),
    min_bp2   = min(bp2, na.rm = TRUE),
    max_bp2   = max(bp2, na.rm = TRUE),
    
    mean_transition_duration =
      mean(transition_duration, na.rm = TRUE),
    
    sd_transition_duration =
      sd(transition_duration, na.rm = TRUE),
    
    min_transition_duration =
      min(transition_duration, na.rm = TRUE),
    
    max_transition_duration =
      max(transition_duration, na.rm = TRUE),
    
    .groups = "drop"
  )

seasonal_cycle_index_2bp_summary

t.test(bp1 ~ group, data = seasonal_cycle_index_2bp_groups)

t.test(bp2 ~ group, data = seasonal_cycle_index_2bp_groups)

t.test(transition_duration ~ group, data = seasonal_cycle_index_2bp_groups)

######### Precipitation
######### Up to 1 bp
precip_1bp<-read.csv("Green_sahara_collapse/Outputs/Stress/vp1/all_grids_veg_by_precip_1bp_summary.csv")
head(precip_1bp)

precip_1bp_groups <- precip_1bp %>%
  left_join(
    veg_consensus_2 %>%
      dplyr::select(grid_id, group),
    by = "grid_id"
  )

# Summary statistics
precip_1bp_groups_summary <- precip_1bp_groups %>%
  group_by(group) %>%
  summarise(
    n = n(),
    
    mean_time_bp = mean(time_bp, na.rm = TRUE),
    sd_time_bp   = sd(time_bp, na.rm = TRUE),
    
    min_time_bp  = min(time_bp, na.rm = TRUE),
    max_time_bp  = max(time_bp, na.rm = TRUE),
    
    .groups = "drop"
  )

precip_1bp_groups_summary

t.test(time_bp ~ group, data = precip_1bp_groups)

#########
# Up to 2 bps
precip_2bp<-read.csv("Green_sahara_collapse/Outputs/Stress/vp2/all_grids_veg_by_precip_2bp_summary.csv")
head(precip_2bp)

precip_2bp <- precip_2bp %>%
  group_by(grid_id) %>%
  
  # dynamically label rows
  mutate(breakpoint = paste0("bp", row_number())) %>%
  
  pivot_wider(
    names_from = breakpoint,
    values_from = time_bp
  ) %>%
  
  mutate(
    transition_duration = bp1 - bp2
  ) %>%
  
  ungroup()
print(precip_2bp, n=26)

precip_2bp_groups <- precip_2bp %>%
  left_join(
    veg_consensus_2 %>%
      dplyr::select(grid_id, group),
    by = "grid_id"
  )

# Summary statistics
precip_2bp_summary <- precip_2bp_groups %>%
  group_by(group) %>%
  summarise(
    n = n(),
    
    mean_bp1 = mean(bp1, na.rm = TRUE),
    sd_bp1   = sd(bp1, na.rm = TRUE),
    min_bp1   = min(bp1, na.rm = TRUE),
    max_bp1   = max(bp1, na.rm = TRUE),
    
    mean_bp2 = mean(bp2, na.rm = TRUE),
    sd_bp2   = sd(bp2, na.rm = TRUE),
    min_bp2   = min(bp2, na.rm = TRUE),
    max_bp2   = max(bp2, na.rm = TRUE),
    
    mean_transition_duration =
      mean(transition_duration, na.rm = TRUE),
    
    sd_transition_duration =
      sd(transition_duration, na.rm = TRUE),
    
    min_transition_duration =
      min(transition_duration, na.rm = TRUE),
    
    max_transition_duration =
      max(transition_duration, na.rm = TRUE),
    
    .groups = "drop"
  )

precip_2bp_summary

t.test(bp1 ~ group, data = precip_2bp_groups)

t.test(bp2 ~ group, data = precip_2bp_groups)

t.test(transition_duration ~ group, data = precip_2bp_groups)

######### Temperature
######### Up to 1 bp
temp_1bp<-read.csv("Green_sahara_collapse/Outputs/Stress/vt1/all_grids_veg_by_temp_1bp_summary.csv")
head(temp_1bp)

temp_1bp_groups <- temp_1bp %>%
  left_join(
    veg_consensus_2 %>%
      dplyr::select(grid_id, group),
    by = "grid_id"
  )

# Summary statistics
temp_1bp_groups_summary <- temp_1bp_groups %>%
  group_by(group) %>%
  summarise(
    n = n(),
    
    mean_time_bp = mean(time_bp, na.rm = TRUE),
    sd_time_bp   = sd(time_bp, na.rm = TRUE),
    
    min_time_bp  = min(time_bp, na.rm = TRUE),
    max_time_bp  = max(time_bp, na.rm = TRUE),
    
    .groups = "drop"
  )

temp_1bp_groups_summary

t.test(time_bp ~ group, data = temp_1bp_groups)

#########
# Up to 2 bps
temp_2bp<-read.csv("Green_sahara_collapse/Outputs/Stress/vt2/all_grids_veg_by_temp_2bp_summary.csv")
head(temp_2bp)

temp_2bp <- temp_2bp %>%
  group_by(grid_id) %>%
  
  # dynamically label rows
  mutate(breakpoint = paste0("bp", row_number())) %>%
  
  pivot_wider(
    names_from = breakpoint,
    values_from = time_bp
  ) %>%
  
  mutate(
    transition_duration = bp1 - bp2
  ) %>%
  
  ungroup()
temp_2bp

temp_2bp_groups <- temp_2bp %>%
  left_join(
    veg_consensus_2 %>%
      dplyr::select(grid_id, group),
    by = "grid_id"
  )

# Summary statistics
temp_2bp_summary <- temp_2bp_groups %>%
  group_by(group) %>%
  summarise(
    n = n(),
    
    mean_bp1 = mean(bp1, na.rm = TRUE),
    sd_bp1   = sd(bp1, na.rm = TRUE),
    min_bp1   = min(bp1, na.rm = TRUE),
    max_bp1   = max(bp1, na.rm = TRUE),
    
    mean_bp2 = mean(bp2, na.rm = TRUE),
    sd_bp2   = sd(bp2, na.rm = TRUE),
    min_bp2   = min(bp2, na.rm = TRUE),
    max_bp2   = max(bp2, na.rm = TRUE),
    
    mean_transition_duration =
      mean(transition_duration, na.rm = TRUE),
    
    sd_transition_duration =
      sd(transition_duration, na.rm = TRUE),
    
    min_transition_duration =
      min(transition_duration, na.rm = TRUE),
    
    max_transition_duration =
      max(transition_duration, na.rm = TRUE),
    
    .groups = "drop"
  )

temp_2bp_summary

t.test(bp1 ~ group, data = temp_2bp_groups)

t.test(bp2 ~ group, data = temp_2bp_groups)

t.test(transition_duration ~ group, data = temp_2bp_groups)

#######################
# Hysteresis loops summary stats
seasonal_cycle_index_hyst<-read.csv("Green_sahara_collapse/Outputs/Hysteresis loops/vi2/hysteresis_area_vi2.csv")
head(seasonal_cycle_index_hyst)

seasonal_cycle_index_hyst_groups <- seasonal_cycle_index_hyst %>%
  left_join(
    veg_consensus_2 %>%
      dplyr::select(grid_id, group),
    by = "grid_id"
  )

# Summary statistics
seasonal_cycle_index_hyst_groups_summary <- seasonal_cycle_index_hyst_groups %>%
  group_by(group) %>%
  summarise(
    n = n(),
    
    mean_time_bp = mean(area, na.rm = TRUE),
    sd_time_bp   = sd(area, na.rm = TRUE),
    
    min_time_bp  = min(area, na.rm = TRUE),
    max_time_bp  = max(area, na.rm = TRUE),
    
    .groups = "drop"
  )

seasonal_cycle_index_hyst_groups_summary

t.test(area ~ group, data = seasonal_cycle_index_hyst_groups)

temp_hyst<-read.csv("Green_sahara_collapse/Outputs/Hysteresis loops/vt2/hysteresis_area_vt2.csv")
head(temp_hyst)

temp_hyst_groups <- temp_hyst %>%
  left_join(
    veg_consensus_2 %>%
      dplyr::select(grid_id, group),
    by = "grid_id"
  )

# Summary statistics
temp_hyst_groups_summary <- temp_hyst_groups %>%
  group_by(group) %>%
  summarise(
    n = n(),
    
    mean_time_bp = mean(area, na.rm = TRUE),
    sd_time_bp   = sd(area, na.rm = TRUE),
    
    min_time_bp  = min(area, na.rm = TRUE),
    max_time_bp  = max(area, na.rm = TRUE),
    
    .groups = "drop"
  )

temp_hyst_groups_summary

t.test(area ~ group, data = temp_hyst_groups)

precip_hyst<-read.csv("Green_sahara_collapse/Outputs/Hysteresis loops/vp2/hysteresis_area_vp2.csv")
head(precip_hyst)

precip_hyst_groups <- precip_hyst %>%
  left_join(
    veg_consensus_2 %>%
      dplyr::select(grid_id, group),
    by = "grid_id"
  )

# Summary statistics
precip_hyst_groups_summary <- precip_hyst_groups %>%
  group_by(group) %>%
  summarise(
    n = n(),
    
    mean_time_bp = mean(area, na.rm = TRUE),
    sd_time_bp   = sd(area, na.rm = TRUE),
    
    min_time_bp  = min(area, na.rm = TRUE),
    max_time_bp  = max(area, na.rm = TRUE),
    
    .groups = "drop"
  )

precip_hyst_groups_summary

t.test(area ~ group, data = precip_hyst_groups)

#####################################################

