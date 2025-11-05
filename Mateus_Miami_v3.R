library(adaptivetau)
library(parallel)
library(deSolve)
library(ggplot2)
library(data.table)
library(here)

# Temperature-Dependent Functions ------------------------------------------
temp_fun <- function(t) 2.91 * 1.25 * sin(2 * pi * (t)/365 + 3.7) + 25.91

b_m <- function(t) (0.07544 + 0.00344 * temp_fun(t))
mu_m <- function(t) {
  tf <- temp_fun(t)
  0.8692 - 0.1590*tf + 0.01116*tf^2 - 0.0003408*tf^3 + 3.809e-6*tf^4
}
eta_b <- function(t) {
  tf <- temp_fun(t)
  0.0591*(-5.4 + 1.8*tf - 0.2124*tf^2 + 0.01015*tf^3 - 0.0001515*tf^4)
}
mu_L <- function(t) {
  tf <- temp_fun(t)
  2.130 - 0.3797*tf + 0.02457*tf^2 - 0.0006778*tf^3 + 0.000006794*tf^4
}
eta_L <- function(t) {
  tf <- temp_fun(t)
  0.00070067 * (tf + 273.15) * exp(13093 * (1/298 - 1/(tf + 273.15))) /
    (1 + exp(28715 * (1/304.6 - 1/(tf + 273.15))))
}

# City Precipitation Functions --------------------------------------------
P7_Brickell <- function(t) 1
P7_MiamiBeach <- function(t) 1
P7_Wynwood <- function(t) 1

# City Configurations -----------------------------------------------------
cities <- list(
  Miami = list(
    Sh0 = 2700000L,
    alpha = 1,
    P7 = P7_Brickell
  )
)

# Global Parameters -------------------------------------------------------
params <- list(
  mu_h = 1/(78*365),
  b_h = 1/(78*365),
  v_h = 1/4,
  eta_m = 1/4,
  eta_h = 1/4,
  beta_mh = 0.13,
  beta_hm = 0.3,
  p = 0.05,
  azim = 0.1,
  t_f = 6*365,
  number_sims = 1000,
  bite_rates = c(0.5, 1, 1.25),
  alpha = c(0.8, 1, 1.2),  # Comma inserted here
  current_bite = 1,       # Comma inserted here
  current_alpha = 1
)

# Initial Conditions Setup ------------------------------------------------
create_initial_conditions <- function(city, t0 = 0) {
  K <- as.integer(2470000L) * params$current_alpha
  LS0 <- as.integer(K * (1 - mu_m(t0)*(eta_L(t0) + mu_L(t0))/(eta_L(t0)*eta_b(t0))))
  Sm0 <- as.integer(LS0 * eta_L(t0)/mu_m(t0))
  
  c(
    Sh = as.integer(city$Sh0 - 1L),
    Eh = 0L,
    Ih = 1L,
    Ah = 0L,
    Rh = 0L,
    Sm = Sm0,
    Em = 0L,
    Im = 0L,
    LS = LS0,
    LI = 0L
  )
}

# Transition Matrix -------------------------------------------------------
transitions <- list(
  c(Eh = +1, Sh = -1), c(Ih = +1, Eh = -1), c(Ah = +1, Eh = -1),
  c(Rh = +1, Ih = -1), c(Rh = +1, Ah = -1),
  
  c(Sh = +1),
  c(Sh = -1),
  c(Eh = -1),
  c(Ah = -1),
  c(Ih = -1),
  c(Rh = -1),
  
  c(Em = +1, Sm = -1), c(Im = +1, Em = -1), c(Sm = -1), c(Em = -1), c(Im = -1),
  
  c(LS = -1), c(LI = -1), c(Sm = +1, LS = -1),
  c(Im = +1, LI = -1), c(LI = +1), c(LS = +1)
)

# Rate Function -----------------------------------------------------------
lvRateF <- function(x, params, t) {
  with(c(as.list(x), params), {
    Nh <- Sh + Eh + Ih + Ah + Rh
    K_val <- as.integer(2470000L * current_alpha)
    
    rates <- c(
      beta_mh * current_bite * b_m(t) * Im * Sh / Nh,
      (1 - azim) * v_h * Eh,
      azim * v_h * Eh,
      eta_h * Ih,
      eta_h * Ah,
      
      b_h * Nh,
      mu_h * Sh,
      mu_h * Eh,
      mu_h * Ah,
      mu_h * Ih,
      mu_h * Rh,
      
      beta_hm * current_bite * b_m(t) * (Ih + Ah) * Sm / Nh,
      eta_m * Em,
      mu_m(t) * Sm,
      mu_m(t) * Em,
      mu_m(t) * Im,
      mu_L(t) * LS,
      mu_L(t) * LI,
      eta_L(t) * LS,
      eta_L(t) * LI,
      pmax(0, eta_b(t) * (1 - (LI + LS)/K_val) * p * Im),
      pmax(0, eta_b(t) * (1 - (LI + LS)/K_val) * (Sm + Em + (1 - p) * Im))
    )
    rates[is.na(rates)] <- 0
    rates
  })
}

# Simulation Function -----------------------------------------------------
run_simulation <- function(city_name, bite_rate, alpha) {
  params$current_bite <<- bite_rate
  params$current_alpha <<- alpha
  city_config <<- cities[[city_name]]
  
  cl <- makeCluster(max(1, detectCores() - 1))
  on.exit(stopCluster(cl))  # Ensure cluster is stopped even if error occurs
  
  clusterEvalQ(cl, {
    library(adaptivetau)
    library(here)
  })
  
  clusterExport(cl, c("params", "city_config", "temp_fun", "b_m", "mu_m",
                      "eta_b", "mu_L", "eta_L", "P7_Brickell", "P7_MiamiBeach", 
                      "P7_Wynwood", "create_initial_conditions", "transitions", 
                      "lvRateF"), envir = environment())
  
  SIMS <- parLapply(cl, 1:params$number_sims, function(i) {
    init <- create_initial_conditions(city_config)
    ssa.adaptivetau(init, transitions, lvRateF, params, params$t_f)
  })
  
  # Process results
  processed <- lapply(SIMS, function(sol) {
    data.frame(time = sol[,"time"], Ih = sol[,"Ih"], Ah = sol[,"Ah"],
               Im = sol[,"Im"], LI = sol[,"LI"], Rh = sol[,"Rh"],
               bite_rate = bite_rate, city = city_name, alpha = alpha)
  })
  
  processed
}

# Main Execution ----------------------------------------------------------
# Loop over each combination of alpha and bite rate
all_results <- list()
for (alp in params$alpha) {
  for (bite in params$bite_rates) {
    for (city in names(cities)) {
      cat("Running", city, "with bite rate", bite, "and alpha", alp, "\n")
      sim_results <- run_simulation(city, bite, alp)
      
      # Convert to data.table and add simulation ID
      all_results[[paste(city, bite, alp, sep = "_")]] <- 
        lapply(seq_along(sim_results), function(i) {
          dt <- as.data.table(sim_results[[i]])
          dt[, sim := i]
          dt
        })
    }
  }
}

# Combine simulation results and calculate total_infectious
plot_data <- rbindlist(unlist(all_results, recursive = FALSE), fill = TRUE)
plot_data[, total_infectious := Ih + Ah + Im + LI]

# Create common time grid for alignment (daily intervals)
common_time <- seq(0, params$t_f, by = 1)

# Compute mean trajectory for total_infectious (as before)
mean_data <- plot_data[, .(time = time, total_infectious = total_infectious), 
                       by = .(city, bite_rate, alpha, sim)][
                         , {
                           interp <- approx(time, total_infectious, xout = common_time, rule = 2, ties = "ordered")
                           data.table(time = interp$x, mean = interp$y)
                         }, by = .(city, bite_rate, alpha, sim)][
                           , .(mean = mean(mean)), by = .(time, city, bite_rate, alpha)
                         ]

# Compute mean trajectory for Rh (Recovered Humans)
mean_Rh_data <- plot_data[, .(time = time, Rh = Rh), 
                          by = .(city, bite_rate, alpha, sim)][
                            , {
                              interp <- approx(time, Rh, xout = common_time, rule = 2, ties = "ordered")
                              data.table(time = interp$x, mean_Rh = interp$y)
                            }, by = .(city, bite_rate, alpha, sim)][
                              , .(mean_Rh = mean(mean_Rh)), by = .(time, city, bite_rate, alpha)
                            ]

library(scales)  # for scales::alpha

#--------------------------
# Improved Plotting Section with Dual y-axis for Rh
# (One image per combination of city, alpha, and bite rate)
#--------------------------
for (city_name in unique(plot_data$city)) {
  for (alp in sort(unique(plot_data$alpha))) {
    for (bite in sort(unique(plot_data$bite_rate))) {
      
      # Subset data for current combination of city, alpha, and bite rate
      plot_sub <- plot_data[city == city_name & alpha == alp & bite_rate == bite]
      mean_sub <- mean_data[city == city_name & alpha == alp & bite_rate == bite]
      mean_Rh_sub <- mean_Rh_data[city == city_name & alpha == alp & bite_rate == bite]
      
      # Compute a scaling factor so that the Rh curve overlays neatly:
      # (Here we align the maximum values of total_infectious and Rh.)
      max_total <- max(plot_sub$total_infectious, na.rm = TRUE)
      max_Rh <- max(plot_sub$Rh, na.rm = TRUE)
      scale_factor <- ifelse(max_Rh > 0, max_total / max_Rh, 1)
      
      # Build the plot with dual y-axis:
      # - The left y-axis shows total_infectious (Ih + Ah + Im + LI).
      # - The right y-axis shows Rh (Recovered Humans), obtained by dividing
      #   the scaled value by scale_factor.
      p <- ggplot() +
        # Plot individual simulation trajectories for total_infectious
        geom_line(
          data = plot_sub,
          aes(x = time, y = total_infectious, group = sim),
          color = "gray70", 
          size = 0.3, 
          alpha = 0.4
        ) +
        # Overlay mean trajectory for total_infectious
        geom_line(
          data = mean_sub,
          aes(x = time, y = mean),
          color = "dodgerblue",
          size = 1.2
        ) +
        # Plot individual simulation trajectories for Rh (scaled by scale_factor)
        geom_line(
          data = plot_sub,
          aes(x = time, y = Rh * scale_factor, group = sim),
          color = "firebrick",
          size = 0.3,
          alpha = 0.4
        ) +
        # Overlay mean trajectory for Rh (scaled)
        geom_line(
          data = mean_Rh_sub,
          aes(x = time, y = mean_Rh * scale_factor),
          color = "firebrick",
          size = 1.2
        ) +
        labs(
          x = "Time (days)",
          title = paste("Infection Dynamics in", city_name, "\n(alpha =", alp, ", bite rate =", bite, ")")
        ) +
        # Define primary y-axis and set up the secondary axis for Rh
        scale_y_continuous(
          name = "Total Infectious (Ih + Ah + Im + LI)",
          sec.axis = sec_axis(~ . / scale_factor, name = "Recovered Humans (Rh)")
        ) +
        theme_bw(base_size = 14) +
        theme(
          plot.title = element_text(hjust = 0.5, face = "bold"),
          axis.title = element_text(face = "bold"),
          panel.grid.major = element_line(color = scales::alpha("gray80", 0.5)),
          panel.grid.minor = element_blank()
        )
      
      # Display and save the plot
      print(p)
      if (!dir.exists(here("plots"))) {
        dir.create(here("plots"))
      }
      fname <- file.path("plots", paste0("plot_", city_name, "_alpha_", alp, "_bite_rate_", bite, ".png"))
      ggsave(filename = fname, plot = p, width = 12, height = 6, dpi = 300)
      cat("Saved plot:", fname, "\n")
      
      rm(plot_sub, mean_sub, mean_Rh_sub)
      gc()
    }
  }
}

#--------------------------
# Export Simulated Trajectories to CSV Files
#--------------------------
# Interpolate simulation data onto common_time for each simulation run
sim_trajs <- plot_data[, {
  interp_out <- approx(time, total_infectious, xout = common_time, rule = 2, ties = "ordered")
  data.table(time = interp_out$x, trajectory = interp_out$y)
}, by = .(city, bite_rate, alpha, sim)]

# Create an output directory for the CSV files
output_folder <- "csv_results"
if (!dir.exists(output_folder)) {
  dir.create(output_folder)
}

# For each unique combination of city, alpha, and bite rate, write a CSV file.
unique_combos <- unique(sim_trajs[, .(city, bite_rate, alpha)])
for (i in 1:nrow(unique_combos)) {
  city_name <- unique_combos$city[i]
  bite_val <- unique_combos$bite_rate[i]
  alp_val <- unique_combos$alpha[i]
  
  # Filter the trajectories for the current combination
  dt_subset <- sim_trajs[city == city_name & bite_rate == bite_val & alpha == alp_val]
  
  # Reshape data to wide format: one column per simulation trajectory
  dt_wide <- dcast(dt_subset, time ~ sim, value.var = "trajectory")
  
  # Define the file name (including city, bite_rate, and alpha)
  file_name <- paste0(output_folder, "/trajectories_", city_name, "_bite_rate_", 
                      bite_val, "_alpha_", alp_val, ".csv")
  
  # Write the CSV file
  fwrite(dt_wide, file = file_name)
  cat("Saved CSV file:", file_name, "\n")
}