################################################################################
# RShiny App for: 
# "Application of an Integrated Markov Chain and Extreme Value Theory 
# Framework for Weather Risk Assessment in a Tropical Climate"
#
# This app presents all results from the MC-EVT analysis in an interactive format
# suitable for general audience presentation
################################################################################

# Load required libraries
library(shiny)
library(shinydashboard)
library(shinythemes)
library(ggplot2)
library(plotly)
library(DT)
library(dplyr)
library(tidyr)
library(lubridate)
library(readxl)
library(ggpubr)
library(gridExtra)
library(extRemes)
library(markovchain)
library(reshape2)
library(corrplot)
library(scales)
library(RColorBrewer)
library(cowplot)

# Set seed for reproducibility
set.seed(2026)

#================================================================================
# 1. LOAD AND PREPARE DATA (Same as original analysis)
#================================================================================

# Read data from Excel file
weather_data <- read_excel("AriviyalN_Data_paper2.xlsx")

# Rename columns
colnames(weather_data) <- c("Time", "Solar_Wm2", "Temp_C", "RH_percent")

# Convert date/time
weather_data$DateTime <- tryCatch({
  lubridate::mdy_hms(weather_data$Time)
}, error = function(e) {
  parse_date_time(weather_data$Time, orders = c("mdy HMS", "mdy HM", "mdy IMS p", "mdy IM p"))
})

if (all(is.na(weather_data$DateTime))) {
  weather_data$DateTime <- as.POSIXct(weather_data$Time, format = "%m/%d/%Y %I:%M:%S %p")
}

if (all(is.na(weather_data$DateTime))) {
  weather_data$DateTime <- as.POSIXct(weather_data$Time * 86400, origin = "1899-12-30")
}

weather_data$Date <- as.Date(weather_data$DateTime)

# Aggregate to daily data
daily_data <- weather_data %>%
  filter(!is.na(Date)) %>%
  group_by(Date) %>%
  summarise(
    Tmax = max(Temp_C, na.rm = TRUE),
    GSR = sum(Solar_Wm2, na.rm = TRUE),
    Tmin = min(Temp_C, na.rm = TRUE),
    Tmean = mean(Temp_C, na.rm = TRUE),
    n_obs = n()
  ) %>%
  filter(!is.na(Tmax) & !is.na(GSR) & is.finite(Tmax) & is.finite(GSR) & n_obs >= 80) %>%
  filter(GSR >= 0, Tmax >= -50 & Tmax <= 60)

# Add monsoon classification
daily_data <- daily_data %>%
  mutate(
    Month_num = month(Date),
    Year = year(Date),
    Monsoon = case_when(
      Month_num %in% c(12, 1, 2) ~ "North-East Monsoon",
      Month_num %in% c(3, 4) ~ "First Inter-Monsoon",
      Month_num %in% c(5, 6, 7, 8, 9) ~ "South-West Monsoon",
      Month_num %in% c(10, 11) ~ "Second Inter-Monsoon"
    ),
    Monsoon = factor(Monsoon, 
                     levels = c("North-East Monsoon", "First Inter-Monsoon", 
                                "South-West Monsoon", "Second Inter-Monsoon"))
  )

#================================================================================
# 2. HELPER FUNCTIONS FOR ANALYSIS
#================================================================================

# Discretize to states
discretize_to_states <- function(x) {
  q1 <- quantile(x, 1/3, na.rm = TRUE)
  q2 <- quantile(x, 2/3, na.rm = TRUE)
  states <- case_when(
    x < q1 ~ "Low",
    x >= q1 & x < q2 ~ "Medium",
    x >= q2 ~ "High"
  )
  return(factor(states, levels = c("Low", "Medium", "High")))
}

# Estimate transition matrix
estimate_transition_matrix <- function(states) {
  state_seq <- as.character(states)
  mc <- markovchainFit(data = state_seq, method = "mle")
  return(mc$estimate@transitionMatrix)
}

# Calculate steady-state distribution
calc_steady_state <- function(P) {
  eigen_P <- eigen(t(P))
  pi <- Re(eigen_P$vectors[, which(abs(Re(eigen_P$values) - 1) < 1e-10)])
  pi <- pi / sum(pi)
  return(pi)
}

# Find optimal threshold using MRL method
find_optimal_threshold <- function(data) {
  x <- sort(data[!is.na(data) & is.finite(data)])
  n <- length(x)
  
  if (n < 10) return(quantile(x, 0.9, na.rm = TRUE))
  
  thresholds <- seq(quantile(x, 0.7), quantile(x, 0.98), length.out = 30)
  mean_excess <- sapply(thresholds, function(u) {
    excess <- x[x > u] - u
    if (length(excess) > 0) mean(excess) else NA
  })
  
  mrl_data <- data.frame(threshold = thresholds, mean_excess = mean_excess) %>%
    filter(!is.na(mean_excess))
  
  if (nrow(mrl_data) >= 5) {
    slopes <- diff(mrl_data$mean_excess) / diff(mrl_data$threshold)
    slope_var <- sapply(3:(length(slopes)-2), function(i) {
      var(slopes[(i-2):(i+2)])
    })
    optimal_idx <- which.min(slope_var) + 2
    return(mrl_data$threshold[optimal_idx])
  } else {
    return(quantile(x, 0.9, na.rm = TRUE))
  }
}

# Fit GPD
fit_gpd <- function(data, threshold) {
  exceedances <- data[data > threshold]
  n_exceed <- length(exceedances)
  
  fit <- tryCatch({
    fevd(data, threshold = threshold, type = "GP", method = "MLE")
  }, error = function(e) NULL)
  
  if (is.null(fit)) return(NULL)
  
  params <- fit$results$par
  return(list(
    scale = params[1],
    shape = params[2],
    n_exceed = n_exceed,
    threshold = threshold,
    exceedance_prob = n_exceed / length(data)
  ))
}

# Calculate return levels
calculate_return_levels <- function(gpd_result, return_periods) {
  if (is.null(gpd_result)) return(NULL)
  
  threshold <- gpd_result$threshold
  scale <- gpd_result$scale
  shape <- gpd_result$shape
  zeta <- gpd_result$exceedance_prob
  
  rl <- sapply(return_periods, function(m) {
    m_zeta <- max(m * zeta, 1e-10)
    if (abs(shape) < 1e-6) {
      return(threshold + scale * log(m_zeta))
    } else {
      term <- (m_zeta)^shape - 1
      if (is.na(term) || !is.finite(term)) return(threshold)
      return(threshold + (scale / shape) * term)
    }
  })
  
  return(data.frame(
    Return_Period = return_periods,
    Return_Level = rl
  ))
}

# Simulate Markov chain
simulate_markov_chain <- function(P, n_steps) {
  states <- c("Low", "Medium", "High")
  pi <- calc_steady_state(P)
  initial_state <- sample(states, 1, prob = pi)
  
  sim_states <- character(n_steps)
  sim_states[1] <- initial_state
  
  for (i in 2:n_steps) {
    current <- which(states == sim_states[i-1])
    sim_states[i] <- sample(states, 1, prob = P[current, ])
  }
  
  return(factor(sim_states, levels = states))
}

#================================================================================
# 3. PROFESSIONAL THEME
#================================================================================

theme_professional <- function() {
  theme_minimal(base_size = 12, base_family = "sans") +
    theme(
      plot.title = element_text(size = 14, face = "bold", hjust = 0.5, 
                                margin = margin(b = 10)),
      plot.subtitle = element_text(size = 11, hjust = 0.5, color = "gray40"),
      axis.title = element_text(size = 12, face = "bold"),
      axis.text = element_text(size = 10, color = "gray20"),
      legend.title = element_text(size = 11, face = "bold"),
      legend.text = element_text(size = 10),
      legend.position = "bottom",
      panel.grid.major = element_line(color = "gray90", size = 0.3),
      panel.grid.minor = element_blank(),
      panel.background = element_rect(fill = "white", color = NA),
      strip.text = element_text(size = 11, face = "bold"),
      strip.background = element_rect(fill = "gray95", color = NA),
      plot.margin = margin(t = 20, r = 20, b = 20, l = 20)
    )
}

monsoon_colors <- c(
  "North-East Monsoon" = "#2C3E50",
  "First Inter-Monsoon" = "#E67E22",
  "South-West Monsoon" = "#2980B9",
  "Second Inter-Monsoon" = "#27AE60"
)

#================================================================================
# 4. RUN ANALYSIS AND PREPARE RESULTS
#================================================================================

# Discretize data
daily_data <- daily_data %>%
  mutate(
    Tmax_state = discretize_to_states(Tmax),
    GSR_state = discretize_to_states(GSR)
  )

# Estimate transition matrices
P_Tmax <- estimate_transition_matrix(daily_data$Tmax_state)
P_GSR <- estimate_transition_matrix(daily_data$GSR_state)

# Calculate steady-state distributions
pi_Tmax <- calc_steady_state(P_Tmax)
pi_GSR <- calc_steady_state(P_GSR)

# Find optimal thresholds
thresh_Tmax <- find_optimal_threshold(daily_data$Tmax)
thresh_GSR <- find_optimal_threshold(daily_data$GSR)

# Fit GPD models
gpd_Tmax <- fit_gpd(daily_data$Tmax, thresh_Tmax)
gpd_GSR <- fit_gpd(daily_data$GSR, thresh_GSR)

# Calculate return levels
return_periods <- c(1, 2, 5, 10, 20, 30, 50, 100, 200, 500, 1000)
rl_Tmax <- calculate_return_levels(gpd_Tmax, return_periods)
rl_GSR <- calculate_return_levels(gpd_GSR, return_periods)

# Simulate data
n_sim <- 10000
sim_Tmax_states <- simulate_markov_chain(P_Tmax, n_sim)
sim_GSR_states <- simulate_markov_chain(P_GSR, n_sim)

# Generate continuous values
generate_values <- function(states, original_data, state_col, value_col) {
  values <- numeric(length(states))
  for (i in seq_along(states)) {
    state_vals <- original_data[[value_col]][original_data[[state_col]] == states[i]]
    if (length(state_vals) > 0) {
      values[i] <- sample(state_vals, 1)
    } else {
      values[i] <- NA
    }
  }
  return(values)
}

sim_Tmax <- generate_values(sim_Tmax_states, daily_data, "Tmax_state", "Tmax")
sim_GSR <- generate_values(sim_GSR_states, daily_data, "GSR_state", "GSR")

sim_data <- data.frame(
  Tmax = sim_Tmax,
  GSR = sim_GSR
) %>% filter(!is.na(Tmax) & !is.na(GSR))

# Estimate return levels from simulated data
estimate_return_levels_from_sim <- function(data, return_periods) {
  sorted_data <- sort(data)
  n <- length(sorted_data)
  rl_empirical <- sapply(return_periods, function(m) {
    pos <- max(1, min(n, n - n/m + 1))
    return(sorted_data[round(pos)])
  })
  return(rl_empirical)
}

rl_Tmax_sim <- estimate_return_levels_from_sim(sim_data$Tmax, return_periods)
rl_GSR_sim <- estimate_return_levels_from_sim(sim_data$GSR, return_periods)

# Calculate validation metrics
rl_Tmax_diff <- rl_Tmax$Return_Level - rl_Tmax_sim
rl_GSR_diff <- rl_GSR$Return_Level - rl_GSR_sim
rl_Tmax_rel_diff <- (rl_Tmax_diff / rl_Tmax$Return_Level) * 100
rl_GSR_rel_diff <- (rl_GSR_diff / rl_GSR$Return_Level) * 100

mae_Tmax <- mean(abs(rl_Tmax_diff), na.rm = TRUE)
rmse_Tmax <- sqrt(mean(rl_Tmax_diff^2, na.rm = TRUE))
mape_Tmax <- mean(abs(rl_Tmax_rel_diff), na.rm = TRUE)

mae_GSR <- mean(abs(rl_GSR_diff), na.rm = TRUE)
rmse_GSR <- sqrt(mean(rl_GSR_diff^2, na.rm = TRUE))
mape_GSR <- mean(abs(rl_GSR_rel_diff), na.rm = TRUE)

# Heatwave analysis
find_consecutive <- function(x, threshold, min_length) {
  runs <- rle(x > threshold)
  runs_indices <- which(runs$values & runs$lengths >= min_length)
  if (length(runs_indices) == 0) return(0)
  return(sum(runs$lengths[runs_indices]))
}

heatwave_days_obs <- find_consecutive(daily_data$Tmax, 35, 3)
heatwave_prob_obs <- heatwave_days_obs / nrow(daily_data)
heatwave_days_sim <- find_consecutive(sim_data$Tmax, 35, 3)
heatwave_prob_sim <- heatwave_days_sim / nrow(sim_data)

#================================================================================
# 5. SHINY APP UI
#================================================================================

ui <- dashboardPage(
  dashboardHeader(
    title = "Weather Risk Assessment Dashboard",
    titleWidth = 350
  ),
  
  dashboardSidebar(
    width = 350,
    sidebarMenu(
      menuItem("Overview", tabName = "overview", icon = icon("dashboard")),
      menuItem("Data Exploration", tabName = "explore", icon = icon("chart-line")),
      menuItem("Markov Chain Analysis", tabName = "markov", icon = icon("project-diagram")),
      menuItem("Extreme Value Analysis", tabName = "evt", icon = icon("mountain")),
      menuItem("Return Levels", tabName = "return", icon = icon("chart-area")),
      menuItem("Model Validation", tabName = "validation", icon = icon("check-circle")),
      menuItem("Risk Assessment", tabName = "risk", icon = icon("exclamation-triangle")),
      menuItem("About", tabName = "about", icon = icon("info-circle"))
    ),
    br(),
    div(
      style = "padding: 15px; color: #7f8c8d; font-size: 12px;",
      HTML("<b>Data:</b> AriviyalN Weather Station<br>"),
      HTML("<b>Period:</b> 2015-2025<br>"),
      HTML("<b>Variables:</b> Tmax, Solar Radiation")
    )
  ),
  
  dashboardBody(
    tags$head(
      tags$style(HTML("
        .content-wrapper, .right-side {
          background-color: #f4f6f9;
        }
        .box {
          border-radius: 10px;
          box-shadow: 0 2px 10px rgba(0,0,0,0.1);
        }
        .box-header {
          font-weight: bold;
          font-size: 16px;
        }
        .info-box {
          border-radius: 10px;
          box-shadow: 0 2px 10px rgba(0,0,0,0.1);
        }
        .small-box {
          border-radius: 10px;
        }
        .value-box {
          background: white;
          padding: 15px;
          border-radius: 10px;
          box-shadow: 0 2px 10px rgba(0,0,0,0.1);
          text-align: center;
          margin-bottom: 20px;
        }
        .value-box .number {
          font-size: 32px;
          font-weight: bold;
          color: #2C3E50;
        }
        .value-box .label {
          font-size: 14px;
          color: #7f8c8d;
        }
      "))
    ),
    
    tabItems(
      #==========================================================
      # OVERVIEW TAB
      #==========================================================
      tabItem(
        tabName = "overview",
        fluidRow(
          box(
            width = 12,
            title = "Welcome to the Weather Risk Assessment Dashboard",
            status = "primary",
            solidHeader = TRUE,
            HTML("
              <p style='font-size: 16px;'>
                This interactive dashboard presents the results of an integrated 
                <b>Markov Chain and Extreme Value Theory (EVT)</b> framework for 
                weather risk assessment in a tropical climate.
              </p>
              <br>
              <div style='display: flex; flex-wrap: wrap; gap: 20px;'>
                <div style='flex: 1; min-width: 200px;'>
                  <h4>📊 Key Features</h4>
                  <ul>
                    <li>Explore daily weather patterns (Tmax & Solar Radiation)</li>
                    <li>View Markov Chain transition probabilities</li>
                    <li>Analyze extreme value distributions</li>
                    <li>Visualize return levels</li>
                    <li>Assess heatwave risks</li>
                  </ul>
                </div>
                <div style='flex: 1; min-width: 200px;'>
                  <h4>📈 Data Summary</h4>
                  <ul>
                    <li><b>Records:</b> ", nrow(daily_data), " days</li>
                    <li><b>Variables:</b> Tmax, Solar Radiation</li>
                    <li><b>Monsoon Seasons:</b> 4</li>
                    <li><b>Analysis Period:</b> 10 years</li>
                  </ul>
                </div>
              </div>
            ")
          )
        ),
        fluidRow(
          valueBoxOutput("total_days"),
          valueBoxOutput("temp_range"),
          valueBoxOutput("radiation_range")
        ),
        fluidRow(
          box(
            width = 12,
            title = "Quick Overview - Time Series",
            status = "primary",
            solidHeader = TRUE,
            plotlyOutput("overview_ts", height = "400px")
          )
        )
      ),
      
      #==========================================================
      # DATA EXPLORATION TAB
      #==========================================================
      tabItem(
        tabName = "explore",
        fluidRow(
          box(
            width = 6,
            title = "Temperature Distribution",
            status = "info",
            solidHeader = TRUE,
            plotlyOutput("dist_temp", height = "350px")
          ),
          box(
            width = 6,
            title = "Solar Radiation Distribution",
            status = "info",
            solidHeader = TRUE,
            plotlyOutput("dist_gsr", height = "350px")
          )
        ),
        fluidRow(
          box(
            width = 12,
            title = "Seasonal Patterns",
            status = "info",
            solidHeader = TRUE,
            plotlyOutput("seasonal_plot", height = "400px")
          )
        ),
        fluidRow(
          box(
            width = 12,
            title = "Summary Statistics",
            status = "info",
            solidHeader = TRUE,
            DTOutput("summary_table")
          )
        )
      ),
      
      #==========================================================
      # MARKOV CHAIN TAB
      #==========================================================
      tabItem(
        tabName = "markov",
        fluidRow(
          box(
            width = 6,
            title = "Temperature Transition Matrix",
            status = "success",
            solidHeader = TRUE,
            plotlyOutput("trans_temp", height = "350px"),
            br(),
            verbatimTextOutput("trans_temp_text")
          ),
          box(
            width = 6,
            title = "Solar Radiation Transition Matrix",
            status = "success",
            solidHeader = TRUE,
            plotlyOutput("trans_gsr", height = "350px"),
            br(),
            verbatimTextOutput("trans_gsr_text")
          )
        ),
        fluidRow(
          box(
            width = 6,
            title = "Temperature Steady-State Distribution",
            status = "success",
            solidHeader = TRUE,
            plotlyOutput("steady_temp", height = "300px")
          ),
          box(
            width = 6,
            title = "Solar Radiation Steady-State Distribution",
            status = "success",
            solidHeader = TRUE,
            plotlyOutput("steady_gsr", height = "300px")
          )
        ),
        fluidRow(
          box(
            width = 12,
            title = "Interpretation",
            status = "success",
            solidHeader = TRUE,
            HTML("
              <h4>What do these matrices tell us?</h4>
              <ul>
                <li><b>Diagonal values</b> show the probability of staying in the same state</li>
                <li><b>High diagonal values</b> indicate persistence in weather conditions</li>
                <li><b>Off-diagonal values</b> show transition probabilities between states</li>
                <li>The <b>steady-state distribution</b> shows the long-term proportion of time in each state</li>
              </ul>
            ")
          )
        )
      ),
      
      #==========================================================
      # EXTREME VALUE ANALYSIS TAB
      #==========================================================
      tabItem(
        tabName = "evt",
        fluidRow(
          box(
            width = 6,
            title = "Temperature MRL Plot",
            status = "warning",
            solidHeader = TRUE,
            plotlyOutput("mrl_temp", height = "350px")
          ),
          box(
            width = 6,
            title = "Solar Radiation MRL Plot",
            status = "warning",
            solidHeader = TRUE,
            plotlyOutput("mrl_gsr", height = "350px")
          )
        ),
        fluidRow(
          box(
            width = 6,
            title = "Temperature GPD Parameters",
            status = "warning",
            solidHeader = TRUE,
            verbatimTextOutput("gpd_temp_params")
          ),
          box(
            width = 6,
            title = "Solar Radiation GPD Parameters",
            status = "warning",
            solidHeader = TRUE,
            verbatimTextOutput("gpd_gsr_params")
          )
        ),
        fluidRow(
          box(
            width = 12,
            title = "What is Extreme Value Theory?",
            status = "warning",
            solidHeader = TRUE,
            HTML("
              <p>
                Extreme Value Theory (EVT) focuses on the statistical behavior of 
                extreme events. The <b>Generalized Pareto Distribution (GPD)</b> 
                models the tail of the distribution above a threshold.
              </p>
              <ul>
                <li><b>Shape parameter (ξ):</b> Determines the tail behavior
                  <ul>
                    <li>ξ > 0: Heavy-tailed (Frechet)</li>
                    <li>ξ = 0: Exponential</li>
                    <li>ξ < 0: Bounded (Weibull)</li>
                  </ul>
                </li>
                <li><b>Scale parameter (σ):</b> Measures the spread of exceedances</li>
                <li><b>Threshold (u):</b> The value above which extremes are defined</li>
              </ul>
            ")
          )
        )
      ),
      
      #==========================================================
      # RETURN LEVELS TAB
      #==========================================================
      tabItem(
        tabName = "return",
        fluidRow(
          box(
            width = 6,
            title = "Temperature Return Levels",
            status = "danger",
            solidHeader = TRUE,
            plotlyOutput("rl_temp_plot", height = "400px")
          ),
          box(
            width = 6,
            title = "Solar Radiation Return Levels",
            status = "danger",
            solidHeader = TRUE,
            plotlyOutput("rl_gsr_plot", height = "400px")
          )
        ),
        fluidRow(
          box(
            width = 12,
            title = "Return Level Tables",
            status = "danger",
            solidHeader = TRUE,
            DTOutput("rl_table")
          )
        ),
        fluidRow(
          box(
            width = 12,
            title = "Interpretation",
            status = "danger",
            solidHeader = TRUE,
            HTML("
              <h4>Understanding Return Levels</h4>
              <ul>
                <li>A <b>50-day return level</b> is the value expected to be exceeded once every 50 days on average</li>
                <li>Higher return periods correspond to more extreme (and rarer) events</li>
                <li>These estimates help in risk assessment and planning</li>
              </ul>
            ")
          )
        )
      ),
      
      #==========================================================
      # MODEL VALIDATION TAB
      #==========================================================
      tabItem(
        tabName = "validation",
        fluidRow(
          box(
            width = 6,
            title = "Temperature: GPD vs Simulation",
            status = "primary",
            solidHeader = TRUE,
            plotlyOutput("val_temp_comp", height = "350px")
          ),
          box(
            width = 6,
            title = "Solar Radiation: GPD vs Simulation",
            status = "primary",
            solidHeader = TRUE,
            plotlyOutput("val_gsr_comp", height = "350px")
          )
        ),
        fluidRow(
          box(
            width = 6,
            title = "Temperature: Relative Difference",
            status = "primary",
            solidHeader = TRUE,
            plotlyOutput("val_temp_diff", height = "350px")
          ),
          box(
            width = 6,
            title = "Solar Radiation: Relative Difference",
            status = "primary",
            solidHeader = TRUE,
            plotlyOutput("val_gsr_diff", height = "350px")
          )
        ),
        fluidRow(
          box(
            width = 6,
            title = "Validation Metrics - Temperature",
            status = "primary",
            solidHeader = TRUE,
            verbatimTextOutput("val_metrics_temp")
          ),
          box(
            width = 6,
            title = "Validation Metrics - Solar Radiation",
            status = "primary",
            solidHeader = TRUE,
            verbatimTextOutput("val_metrics_gsr")
          )
        ),
        fluidRow(
          box(
            width = 12,
            title = "Validation Summary",
            status = "primary",
            solidHeader = TRUE,
            verbatimTextOutput("val_summary")
          )
        )
      ),
      
      #==========================================================
      # RISK ASSESSMENT TAB
      #==========================================================
      tabItem(
        tabName = "risk",
        fluidRow(
          valueBoxOutput("heatwave_obs"),
          valueBoxOutput("heatwave_sim"),
          valueBoxOutput("heatwave_risk")
        ),
        fluidRow(
          box(
            width = 12,
            title = "Heatwave Analysis",
            status = "danger",
            solidHeader = TRUE,
            HTML("
              <h4>What is a Heatwave?</h4>
              <p>Definition: <b>3 or more consecutive days</b> with maximum temperature exceeding 35°C</p>
              <hr>
              <h4>Key Findings</h4>
            "),
            verbatimTextOutput("heatwave_details"),
            br(),
            plotlyOutput("heatwave_plot", height = "300px")
          )
        ),
        fluidRow(
          box(
            width = 6,
            title = "Risk Categories",
            status = "danger",
            solidHeader = TRUE,
            HTML("
              <div style='padding: 10px;'>
                <div style='background: #27AE60; color: white; padding: 10px; border-radius: 5px; margin-bottom: 10px;'>
                  <b>Low Risk</b>: Heatwave probability < 5%
                </div>
                <div style='background: #F39C12; color: white; padding: 10px; border-radius: 5px; margin-bottom: 10px;'>
                  <b>Moderate Risk</b>: Heatwave probability 5-15%
                </div>
                <div style='background: #E74C3C; color: white; padding: 10px; border-radius: 5px; margin-bottom: 10px;'>
                  <b>High Risk</b>: Heatwave probability > 15%
                </div>
              </div>
            ")
          ),
          box(
            width = 6,
            title = "Recommendations",
            status = "danger",
            solidHeader = TRUE,
            HTML("
              <ul>
                <li><b>Early Warning Systems</b>: Implement heatwave early warning</li>
                <li><b>Public Health</b>: Develop heat action plans</li>
                <li><b>Agriculture</b>: Adjust planting schedules</li>
                <li><b>Infrastructure</b>: Design for extreme temperatures</li>
              </ul>
            ")
          )
        )
      ),
      
      #==========================================================
      # ABOUT TAB
      #==========================================================
      tabItem(
        tabName = "about",
        fluidRow(
          box(
            width = 12,
            title = "About This Dashboard",
            status = "primary",
            solidHeader = TRUE,
            HTML("
              <h4>Application of an Integrated Markov Chain and Extreme Value Theory Framework for Weather Risk Assessment in a Tropical Climate</h4>
              <br>
              <p><b>Authors:</b> Mayooran Thevaraja, Chandramohan Thuvaragan, Noel Aloysius</p>
              <p><b>Institution:</b> University of Jaffna, Sri Lanka</p>
              <hr>
              <h4>Methodology</h4>
              <ul>
                <li><b>Markov Chain</b>: Models state transitions (Low, Medium, High)</li>
                <li><b>Extreme Value Theory</b>: Models tail behavior using GPD</li>
                <li><b>Integration</b>: MC-EVT simulation for risk assessment</li>
              </ul>
              <hr>
              <h4>Data Source</h4>
              <p>AriviyalN Weather Station, Jaffna, Sri Lanka (2015-2025)</p>
              <hr>
              <h4>Interactive Features</h4>
              <ul>
                <li>Hover over plots for detailed values</li>
                <li>Use the sidebar to navigate between sections</li>
                <li>All plots are interactive (zoom, pan, hover)</li>
              </ul>
            ")
          )
        )
      )
    )
  )
)

#================================================================================
# 6. SHINY APP SERVER
#================================================================================

server <- function(input, output, session) {
  
  #==========================================================
  # OVERVIEW TAB
  #==========================================================
  
  output$total_days <- renderValueBox({
    valueBox(
      value = nrow(daily_data),
      subtitle = "Total Days Analyzed",
      icon = icon("calendar"),
      color = "blue"
    )
  })
  
  output$temp_range <- renderValueBox({
    valueBox(
      value = paste0(round(min(daily_data$Tmax), 1), " - ", 
                     round(max(daily_data$Tmax), 1), " °C"),
      subtitle = "Temperature Range",
      icon = icon("thermometer-half"),
      color = "red"
    )
  })
  
  output$radiation_range <- renderValueBox({
    valueBox(
      value = paste0(round(min(daily_data$GSR)/1000, 1), " - ", 
                     round(max(daily_data$GSR)/1000, 1), " kW/m²"),
      subtitle = "Solar Radiation Range",
      icon = icon("sun"),
      color = "yellow"
    )
  })
  
  output$overview_ts <- renderPlotly({
    p1 <- ggplot(daily_data, aes(x = Date, y = Tmax)) +
      geom_line(color = "#C0392B", alpha = 0.7) +
      geom_smooth(method = "loess", se = TRUE, color = "#E74C3C", 
                  fill = "#F1948A", alpha = 0.3) +
      labs(title = "Daily Maximum Temperature", y = "Temperature (°C)", x = "Date") +
      theme_professional() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1))
    
    p2 <- ggplot(daily_data, aes(x = Date, y = GSR/1000)) +
      geom_line(color = "#D35400", alpha = 0.7) +
      geom_smooth(method = "loess", se = TRUE, color = "#E67E22", 
                  fill = "#F5CBA7", alpha = 0.3) +
      labs(title = "Daily Solar Radiation", y = "Radiation (kW/m²)", x = "Date") +
      scale_y_continuous(labels = comma) +
      theme_professional() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1))
    
    # Combine plots using subplot
    subplot(
      ggplotly(p1, tooltip = c("x", "y")),
      ggplotly(p2, tooltip = c("x", "y")),
      nrows = 2, heights = c(0.5, 0.5), shareX = TRUE
    ) %>%
      layout(
        title = "Time Series Overview",
        hoverlabel = list(bgcolor = "white", font = list(size = 12))
      )
  })
  
  #==========================================================
  # DATA EXPLORATION TAB
  #==========================================================
  
  output$dist_temp <- renderPlotly({
    p <- ggplot(daily_data, aes(x = Tmax)) +
      geom_histogram(aes(y = after_stat(density)), bins = 35, 
                     fill = "#E74C3C", color = "white", alpha = 0.7) +
      geom_density(color = "black", size = 1.2) +
      labs(title = "Temperature Distribution", x = "Temperature (°C)", y = "Density") +
      theme_professional()
    ggplotly(p, tooltip = c("x", "y"))
  })
  
  output$dist_gsr <- renderPlotly({
    p <- ggplot(daily_data, aes(x = GSR/1000)) +
      geom_histogram(aes(y = after_stat(density)), bins = 35, 
                     fill = "#F39C12", color = "white", alpha = 0.7) +
      geom_density(color = "black", size = 1.2) +
      labs(title = "Solar Radiation Distribution", x = "Radiation (kW/m²)", y = "Density") +
      theme_professional()
    ggplotly(p, tooltip = c("x", "y"))
  })
  
  output$seasonal_plot <- renderPlotly({
    p1 <- ggplot(daily_data, aes(x = Monsoon, y = Tmax, fill = Monsoon)) +
      geom_boxplot(alpha = 0.8) +
      stat_summary(fun = mean, geom = "point", shape = 18, size = 4, color = "black") +
      scale_fill_manual(values = monsoon_colors) +
      labs(title = "Temperature by Monsoon", y = "Tmax (°C)", x = NULL) +
      theme_professional() +
      theme(legend.position = "none")
    
    p2 <- ggplot(daily_data, aes(x = Monsoon, y = GSR/1000, fill = Monsoon)) +
      geom_boxplot(alpha = 0.8) +
      stat_summary(fun = mean, geom = "point", shape = 18, size = 4, color = "black") +
      scale_fill_manual(values = monsoon_colors) +
      labs(title = "Solar Radiation by Monsoon", y = "GSR (kW/m²)", x = NULL) +
      theme_professional() +
      theme(legend.position = "none")
    
    subplot(
      ggplotly(p1, tooltip = c("y", "x")),
      ggplotly(p2, tooltip = c("y", "x")),
      nrows = 1, shareX = TRUE
    ) %>%
      layout(title = "Seasonal Patterns", hoverlabel = list(bgcolor = "white"))
  })
  
  output$summary_table <- renderDT({
    monsoon_stats <- daily_data %>%
      group_by(Monsoon) %>%
      summarise(
        Days = n(),
        Tmax_Mean = round(mean(Tmax, na.rm = TRUE), 2),
        Tmax_SD = round(sd(Tmax, na.rm = TRUE), 2),
        Tmax_Min = round(min(Tmax, na.rm = TRUE), 2),
        Tmax_Max = round(max(Tmax, na.rm = TRUE), 2),
        GSR_Mean = round(mean(GSR/1000, na.rm = TRUE), 2),
        GSR_SD = round(sd(GSR/1000, na.rm = TRUE), 2)
      )
    
    datatable(
      monsoon_stats,
      options = list(
        pageLength = 10,
        dom = 'Bfrtip',
        buttons = c('copy', 'csv', 'excel')
      ),
      rownames = FALSE,
      caption = "Monsoon Season Statistics"
    ) %>%
      formatStyle(columns = 1:8, backgroundColor = 'white')
  })
  
  #==========================================================
  # MARKOV CHAIN TAB
  #==========================================================
  
  output$trans_temp <- renderPlotly({
    P_df <- as.data.frame(P_Tmax)
    P_df$From <- rownames(P_df)
    P_melt <- melt(P_df, id.vars = "From", variable.name = "To", value.name = "Probability")
    
    p <- ggplot(P_melt, aes(x = To, y = From, fill = Probability, text = paste0(
      "From: ", From, "<br>To: ", To, "<br>Probability: ", round(Probability, 3)
    ))) +
      geom_tile(color = "white", size = 0.5) +
      geom_text(aes(label = sprintf("%.3f", Probability)), 
                size = 4, fontface = "bold", color = "black") +
      scale_fill_gradient2(low = "white", mid = "#3498DB", high = "#2C3E50", 
                           midpoint = 0.5, limits = c(0, 1)) +
      labs(title = "Temperature Transition Matrix", x = "To State", y = "From State") +
      theme_professional() +
      theme(panel.grid = element_blank(), legend.position = "none")
    
    ggplotly(p, tooltip = "text")
  })
  
  output$trans_temp_text <- renderPrint({
    cat("Temperature Transition Matrix:\n")
    print(round(P_Tmax, 3))
  })
  
  output$trans_gsr <- renderPlotly({
    P_df <- as.data.frame(P_GSR)
    P_df$From <- rownames(P_df)
    P_melt <- melt(P_df, id.vars = "From", variable.name = "To", value.name = "Probability")
    
    p <- ggplot(P_melt, aes(x = To, y = From, fill = Probability, text = paste0(
      "From: ", From, "<br>To: ", To, "<br>Probability: ", round(Probability, 3)
    ))) +
      geom_tile(color = "white", size = 0.5) +
      geom_text(aes(label = sprintf("%.3f", Probability)), 
                size = 4, fontface = "bold", color = "black") +
      scale_fill_gradient2(low = "white", mid = "#F39C12", high = "#D35400", 
                           midpoint = 0.5, limits = c(0, 1)) +
      labs(title = "Solar Radiation Transition Matrix", x = "To State", y = "From State") +
      theme_professional() +
      theme(panel.grid = element_blank(), legend.position = "none")
    
    ggplotly(p, tooltip = "text")
  })
  
  output$trans_gsr_text <- renderPrint({
    cat("Solar Radiation Transition Matrix:\n")
    print(round(P_GSR, 3))
  })
  
  output$steady_temp <- renderPlotly({
    df <- data.frame(
      State = c("Low", "Medium", "High"),
      Probability = pi_Tmax
    )
    
    p <- ggplot(df, aes(x = State, y = Probability, fill = State, text = paste0(
      "State: ", State, "<br>Probability: ", round(Probability * 100, 1), "%"
    ))) +
      geom_bar(stat = "identity", alpha = 0.8) +
      scale_fill_manual(values = c("Low" = "#3498DB", "Medium" = "#F39C12", "High" = "#E74C3C")) +
      labs(title = "Steady-State Distribution", y = "Probability", x = "State") +
      theme_professional() +
      theme(legend.position = "none") +
      scale_y_continuous(labels = percent_format())
    
    ggplotly(p, tooltip = "text")
  })
  
  output$steady_gsr <- renderPlotly({
    df <- data.frame(
      State = c("Low", "Medium", "High"),
      Probability = pi_GSR
    )
    
    p <- ggplot(df, aes(x = State, y = Probability, fill = State, text = paste0(
      "State: ", State, "<br>Probability: ", round(Probability * 100, 1), "%"
    ))) +
      geom_bar(stat = "identity", alpha = 0.8) +
      scale_fill_manual(values = c("Low" = "#3498DB", "Medium" = "#F39C12", "High" = "#E74C3C")) +
      labs(title = "Steady-State Distribution", y = "Probability", x = "State") +
      theme_professional() +
      theme(legend.position = "none") +
      scale_y_continuous(labels = percent_format())
    
    ggplotly(p, tooltip = "text")
  })
  
  #==========================================================
  # EXTREME VALUE ANALYSIS TAB
  #==========================================================
  
  output$mrl_temp <- renderPlotly({
    x <- sort(daily_data$Tmax[!is.na(daily_data$Tmax) & is.finite(daily_data$Tmax)])
    thresholds <- seq(quantile(x, 0.7), quantile(x, 0.98), length.out = 30)
    mean_excess <- sapply(thresholds, function(u) {
      excess <- x[x > u] - u
      if (length(excess) > 0) mean(excess) else NA
    })
    
    mrl_data <- data.frame(threshold = thresholds, mean_excess = mean_excess) %>%
      filter(!is.na(mean_excess))
    
    p <- ggplot(mrl_data, aes(x = threshold, y = mean_excess)) +
      geom_point(size = 2.5, color = "#2C3E50", alpha = 0.6) +
      geom_line(color = "#2C3E50", alpha = 0.4) +
      geom_vline(xintercept = thresh_Tmax, linetype = "dashed", color = "#E74C3C", size = 1) +
      annotate("text", x = thresh_Tmax, y = max(mrl_data$mean_excess) * 0.9,
               label = paste("Threshold =", round(thresh_Tmax, 2)), 
               color = "#E74C3C", hjust = -0.1, fontface = "bold") +
      labs(title = "Temperature Mean Residual Life", 
           x = "Threshold (°C)", y = "Mean Excess") +
      theme_professional()
    
    ggplotly(p, tooltip = c("x", "y"))
  })
  
  output$mrl_gsr <- renderPlotly({
    x <- sort(daily_data$GSR[!is.na(daily_data$GSR) & is.finite(daily_data$GSR)])
    thresholds <- seq(quantile(x, 0.7), quantile(x, 0.98), length.out = 30)
    mean_excess <- sapply(thresholds, function(u) {
      excess <- x[x > u] - u
      if (length(excess) > 0) mean(excess) else NA
    })
    
    mrl_data <- data.frame(threshold = thresholds, mean_excess = mean_excess) %>%
      filter(!is.na(mean_excess))
    
    p <- ggplot(mrl_data, aes(x = threshold, y = mean_excess)) +
      geom_point(size = 2.5, color = "#2C3E50", alpha = 0.6) +
      geom_line(color = "#2C3E50", alpha = 0.4) +
      geom_vline(xintercept = thresh_GSR, linetype = "dashed", color = "#E67E22", size = 1) +
      annotate("text", x = thresh_GSR, y = max(mrl_data$mean_excess) * 0.9,
               label = paste("Threshold =", round(thresh_GSR, 2)), 
               color = "#E67E22", hjust = -0.1, fontface = "bold") +
      labs(title = "Solar Radiation Mean Residual Life", 
           x = "Threshold (W/m²)", y = "Mean Excess") +
      theme_professional()
    
    ggplotly(p, tooltip = c("x", "y"))
  })
  
  output$gpd_temp_params <- renderPrint({
    if (!is.null(gpd_Tmax)) {
      cat("Temperature GPD Parameters:\n")
      cat("====================================\n")
      cat("Scale (σ):", round(gpd_Tmax$scale, 4), "\n")
      cat("Shape (ξ):", round(gpd_Tmax$shape, 4), "\n")
      cat("Threshold (u):", round(gpd_Tmax$threshold, 2), "°C\n")
      cat("Exceedances (n):", gpd_Tmax$n_exceed, "\n")
      cat("Exceedance Probability:", round(gpd_Tmax$exceedance_prob * 100, 2), "%\n")
      cat("\nShape Interpretation:\n")
      if (gpd_Tmax$shape > 0.1) {
        cat("  Heavy-tailed distribution (ξ > 0.1)\n")
        cat("  → Extreme events are more likely than exponential model\n")
      } else if (gpd_Tmax$shape > -0.1) {
        cat("  Near-exponential tail (ξ ≈ 0)\n")
        cat("  → Moderate extreme behavior\n")
      } else {
        cat("  Light-tailed distribution (ξ < 0)\n")
        cat("  → Bounded extremes\n")
      }
    } else {
      cat("GPD fitting failed for Temperature")
    }
  })
  
  output$gpd_gsr_params <- renderPrint({
    if (!is.null(gpd_GSR)) {
      cat("Solar Radiation GPD Parameters:\n")
      cat("====================================\n")
      cat("Scale (σ):", round(gpd_GSR$scale, 4), "\n")
      cat("Shape (ξ):", round(gpd_GSR$shape, 4), "\n")
      cat("Threshold (u):", round(gpd_GSR$threshold, 2), "W/m²\n")
      cat("Exceedances (n):", gpd_GSR$n_exceed, "\n")
      cat("Exceedance Probability:", round(gpd_GSR$exceedance_prob * 100, 2), "%\n")
      cat("\nShape Interpretation:\n")
      if (gpd_GSR$shape > 0.1) {
        cat("  Heavy-tailed distribution (ξ > 0.1)\n")
        cat("  → Extreme events are more likely than exponential model\n")
      } else if (gpd_GSR$shape > -0.1) {
        cat("  Near-exponential tail (ξ ≈ 0)\n")
        cat("  → Moderate extreme behavior\n")
      } else {
        cat("  Light-tailed distribution (ξ < 0)\n")
        cat("  → Bounded extremes\n")
      }
    } else {
      cat("GPD fitting failed for Solar Radiation")
    }
  })
  
  #==========================================================
  # RETURN LEVELS TAB
  #==========================================================
  
  output$rl_temp_plot <- renderPlotly({
    p <- ggplot(rl_Tmax, aes(x = Return_Period, y = Return_Level)) +
      geom_line(color = "#2C3E50", size = 1.2) +
      geom_point(size = 3, color = "#2980B9", alpha = 0.7) +
      scale_x_log10(breaks = c(1, 5, 10, 20, 50, 100, 200, 500, 1000)) +
      labs(title = "Temperature Return Levels", 
           x = "Return Period (days)", y = "Return Level (°C)") +
      theme_professional()
    
    ggplotly(p, tooltip = c("x", "y"))
  })
  
  output$rl_gsr_plot <- renderPlotly({
    p <- ggplot(rl_GSR, aes(x = Return_Period, y = Return_Level)) +
      geom_line(color = "#2C3E50", size = 1.2) +
      geom_point(size = 3, color = "#E67E22", alpha = 0.7) +
      scale_x_log10(breaks = c(1, 5, 10, 20, 50, 100, 200, 500, 1000)) +
      labs(title = "Solar Radiation Return Levels", 
           x = "Return Period (days)", y = "Return Level (W/m²)") +
      theme_professional()
    
    ggplotly(p, tooltip = c("x", "y"))
  })
  
  output$rl_table <- renderDT({
    rl_combined <- data.frame(
      Return_Period = return_periods,
      Tmax_Return_Level = round(rl_Tmax$Return_Level, 2),
      GSR_Return_Level = round(rl_GSR$Return_Level, 2)
    )
    
    datatable(
      rl_combined,
      options = list(
        pageLength = 15,
        dom = 'Bfrtip',
        buttons = c('copy', 'csv', 'excel')
      ),
      rownames = FALSE,
      caption = "Return Levels for Different Return Periods"
    ) %>%
      formatStyle(
        columns = 1:3,
        backgroundColor = 'white'
      )
  })
  
  #==========================================================
  # MODEL VALIDATION TAB
  #==========================================================
  
  output$val_temp_comp <- renderPlotly({
    df <- data.frame(
      Return_Period = return_periods,
      GPD = rl_Tmax$Return_Level,
      Simulation = rl_Tmax_sim
    )
    
    p <- ggplot(df, aes(x = Return_Period)) +
      geom_line(aes(y = GPD, color = "GPD"), size = 1.2) +
      geom_point(aes(y = GPD, color = "GPD"), size = 2) +
      geom_line(aes(y = Simulation, color = "Simulation"), size = 1.2, linetype = "dashed") +
      geom_point(aes(y = Simulation, color = "Simulation"), size = 2, shape = 1) +
      scale_color_manual(values = c("GPD" = "#2C3E50", "Simulation" = "#E74C3C")) +
      scale_x_log10(breaks = c(1, 5, 10, 20, 50, 100, 200, 500, 1000)) +
      labs(title = "Temperature: GPD vs Simulation", 
           x = "Return Period (days)", y = "Return Level (°C)", color = "Method") +
      theme_professional()
    
    ggplotly(p, tooltip = c("x", "y"))
  })
  
  output$val_gsr_comp <- renderPlotly({
    df <- data.frame(
      Return_Period = return_periods,
      GPD = rl_GSR$Return_Level,
      Simulation = rl_GSR_sim
    )
    
    p <- ggplot(df, aes(x = Return_Period)) +
      geom_line(aes(y = GPD, color = "GPD"), size = 1.2) +
      geom_point(aes(y = GPD, color = "GPD"), size = 2) +
      geom_line(aes(y = Simulation, color = "Simulation"), size = 1.2, linetype = "dashed") +
      geom_point(aes(y = Simulation, color = "Simulation"), size = 2, shape = 1) +
      scale_color_manual(values = c("GPD" = "#2C3E50", "Simulation" = "#E67E22")) +
      scale_x_log10(breaks = c(1, 5, 10, 20, 50, 100, 200, 500, 1000)) +
      labs(title = "Solar Radiation: GPD vs Simulation", 
           x = "Return Period (days)", y = "Return Level (W/m²)", color = "Method") +
      theme_professional()
    
    ggplotly(p, tooltip = c("x", "y"))
  })
  
  output$val_temp_diff <- renderPlotly({
    df <- data.frame(
      Return_Period = return_periods,
      Relative_Diff = rl_Tmax_rel_diff
    )
    
    p <- ggplot(df, aes(x = Return_Period, y = Relative_Diff)) +
      geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
      geom_ribbon(aes(ymin = -5, ymax = 5), fill = "#2C3E50", alpha = 0.1) +
      geom_line(color = "#2C3E50", size = 1.2) +
      geom_point(color = "#2C3E50", size = 3, alpha = 0.7) +
      scale_x_log10(breaks = c(1, 5, 10, 20, 50, 100, 200, 500, 1000)) +
      labs(title = "Temperature: Relative Difference", 
           x = "Return Period (days)", y = "Relative Difference (%)") +
      theme_professional()
    
    ggplotly(p, tooltip = c("x", "y"))
  })
  
  output$val_gsr_diff <- renderPlotly({
    df <- data.frame(
      Return_Period = return_periods,
      Relative_Diff = rl_GSR_rel_diff
    )
    
    p <- ggplot(df, aes(x = Return_Period, y = Relative_Diff)) +
      geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
      geom_ribbon(aes(ymin = -5, ymax = 5), fill = "#E67E22", alpha = 0.1) +
      geom_line(color = "#E67E22", size = 1.2) +
      geom_point(color = "#E67E22", size = 3, alpha = 0.7) +
      scale_x_log10(breaks = c(1, 5, 10, 20, 50, 100, 200, 500, 1000)) +
      labs(title = "Solar Radiation: Relative Difference", 
           x = "Return Period (days)", y = "Relative Difference (%)") +
      theme_professional()
    
    ggplotly(p, tooltip = c("x", "y"))
  })
  
  output$val_metrics_temp <- renderPrint({
    cat("Temperature Validation Metrics:\n")
    cat("====================================\n")
    cat("MAE (Mean Absolute Error):", round(mae_Tmax, 3), "°C\n")
    cat("RMSE (Root Mean Square Error):", round(rmse_Tmax, 3), "°C\n")
    cat("MAPE (Mean Absolute Percentage Error):", round(mape_Tmax, 2), "%\n")
    cat("\nInterpretation:\n")
    if (mape_Tmax < 2) {
      cat("✓ Excellent agreement (<2%)\n")
    } else if (mape_Tmax < 5) {
      cat("✓ Good agreement (2-5%)\n")
    } else if (mape_Tmax < 10) {
      cat("⚠ Moderate agreement (5-10%)\n")
    } else {
      cat("✗ Poor agreement (>10%)\n")
    }
  })
  
  output$val_metrics_gsr <- renderPrint({
    cat("Solar Radiation Validation Metrics:\n")
    cat("====================================\n")
    cat("MAE (Mean Absolute Error):", round(mae_GSR, 3), "W/m²\n")
    cat("RMSE (Root Mean Square Error):", round(rmse_GSR, 3), "W/m²\n")
    cat("MAPE (Mean Absolute Percentage Error):", round(mape_GSR, 2), "%\n")
    cat("\nInterpretation:\n")
    if (mape_GSR < 2) {
      cat("✓ Excellent agreement (<2%)\n")
    } else if (mape_GSR < 5) {
      cat("✓ Good agreement (2-5%)\n")
    } else if (mape_GSR < 10) {
      cat("⚠ Moderate agreement (5-10%)\n")
    } else {
      cat("✗ Poor agreement (>10%)\n")
    }
  })
  
  output$val_summary <- renderPrint({
    cat("Validation Summary\n")
    cat("====================================\n")
    cat("Overall Assessment:\n")
    if (mape_Tmax < 5 && mape_GSR < 5) {
      cat("✓ The MC-EVT model successfully reproduces return level estimates\n")
      cat("  Both variables show good agreement between GPD and simulation\n")
      cat("\nKey Return Period Differences:\n")
    } else if (mape_Tmax < 10 && mape_GSR < 10) {
      cat("⚠ The model shows moderate agreement for return levels\n")
      cat("  Some deviations are within acceptable limits\n")
      cat("\nKey Return Period Differences:\n")
    } else {
      cat("✗ Significant discrepancies observed\n")
      cat("  Consider reviewing model assumptions\n")
      cat("\nKey Return Period Differences:\n")
    }
    
    # Show 50-day and 100-day differences
    rl_50_diff_temp <- rl_Tmax_rel_diff[rl_Tmax$Return_Period == 50]
    rl_100_diff_temp <- rl_Tmax_rel_diff[rl_Tmax$Return_Period == 100]
    rl_50_diff_gsr <- rl_GSR_rel_diff[rl_GSR$Return_Period == 50]
    rl_100_diff_gsr <- rl_GSR_rel_diff[rl_GSR$Return_Period == 100]
    
    cat(sprintf("  50-day return level: %.1f%% (Tmax), %.1f%% (GSR)\n", 
                rl_50_diff_temp, rl_50_diff_gsr))
    cat(sprintf("  100-day return level: %.1f%% (Tmax), %.1f%% (GSR)\n", 
                rl_100_diff_temp, rl_100_diff_gsr))
  })
  
  #==========================================================
  # RISK ASSESSMENT TAB
  #==========================================================
  
  output$heatwave_obs <- renderValueBox({
    valueBox(
      value = paste0(round(heatwave_prob_obs * 100, 1), "%"),
      subtitle = "Observed Heatwave Probability",
      icon = icon("thermometer-full"),
      color = "red"
    )
  })
  
  output$heatwave_sim <- renderValueBox({
    valueBox(
      value = paste0(round(heatwave_prob_sim * 100, 1), "%"),
      subtitle = "Simulated Heatwave Probability",
      icon = icon("chart-line"),
      color = "blue"
    )
  })
  
  output$heatwave_risk <- renderValueBox({
    avg_prob <- mean(c(heatwave_prob_obs, heatwave_prob_sim))
    risk_level <- ifelse(avg_prob < 0.05, "Low", 
                         ifelse(avg_prob < 0.15, "Moderate", "High"))
    color <- ifelse(avg_prob < 0.05, "green", 
                    ifelse(avg_prob < 0.15, "yellow", "red"))
    
    valueBox(
      value = risk_level,
      subtitle = "Overall Risk Level",
      icon = icon("exclamation-triangle"),
      color = color
    )
  })
  
  output$heatwave_details <- renderPrint({
    cat("Heatwave Definition: 3+ consecutive days with Tmax > 35°C\n")
    cat("========================================================\n")
    cat("Observed Data:\n")
    cat(sprintf("  Heatwave days: %d days\n", heatwave_days_obs))
    cat(sprintf("  Probability: %.2f%%\n", heatwave_prob_obs * 100))
    cat("\nSimulated Data (10,000 days):\n")
    cat(sprintf("  Heatwave days: %d days\n", heatwave_days_sim))
    cat(sprintf("  Probability: %.2f%%\n", heatwave_prob_sim * 100))
    cat("\nComparison:\n")
    diff_prob <- (heatwave_prob_sim - heatwave_prob_obs) * 100
    cat(sprintf("  Simulation vs Observed: %.2f%% difference\n", diff_prob))
    if (abs(diff_prob) < 1) {
      cat("  ✓ Excellent agreement between observed and simulated\n")
    } else if (abs(diff_prob) < 3) {
      cat("  ✓ Good agreement between observed and simulated\n")
    } else {
      cat("  ⚠ Some deviation between observed and simulated\n")
    }
  })
  
  output$heatwave_plot <- renderPlotly({
    # Create comparison data
    df <- data.frame(
      Type = c("Observed", "Simulated"),
      Probability = c(heatwave_prob_obs, heatwave_prob_sim) * 100
    )
    
    p <- ggplot(df, aes(x = Type, y = Probability, fill = Type, 
                        text = paste0(Type, "<br>Probability: ", round(Probability, 2), "%"))) +
      geom_bar(stat = "identity", alpha = 0.8) +
      scale_fill_manual(values = c("Observed" = "#2C3E50", "Simulated" = "#E74C3C")) +
      labs(title = "Heatwave Probability Comparison", 
           y = "Probability (%)", x = "") +
      theme_professional() +
      theme(legend.position = "none") +
      ylim(0, max(df$Probability) * 1.2)
    
    ggplotly(p, tooltip = "text")
  })
}

#================================================================================
# 7. RUN THE APP
#================================================================================

# Run the application
shinyApp(ui = ui, server = server)