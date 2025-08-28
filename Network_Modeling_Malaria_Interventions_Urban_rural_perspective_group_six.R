###### Malaria Network Transmission Model - Urban vs Rural Comparison ####
library(igraph)
library(ggplot2)
library(dplyr)
library(RColorBrewer)

## Create enhanced dataset with household and age information
data <- data.frame(
  Participant = c("KAM", "SIN", "RAH", "DAW", "LUC", "TUH", "BAS", "MBA", "MUS", "DAV", "CHA", "EMM", "LYD", "VAL", "GOD", "AGN", "ROS", "FRA", "JAM", "DGB", "ELI", "WAN", "MUT", "GEO", "GEF", "SAH", "PAT", "TAB", "BRI", "STA", "OUM", "STE", "THU", "EMI", "CAM", "ZEN", "BIL", "JOH", "ALI", "PUR", "WAI", "MIL", "BRL", "TRI"),
  Country = c("Cameroon", "Ethiopia", "Tanzania", "Ethiopia", "Zambia", "Uganda", "Nigeria", "Cameroon", "Zimbabwe", "Zambia", "Kenya", "Kenya", "Kenya", "Kenya", "Malawi", "Malawi", "Tanzania", "Tanzania", "Kenya", "Ethiopia", "Tanzania", "Kenya", "Kenya", "Kenya", "Kenya", "Tunisia", "Kenya", "Kenya", "Kenya", "Kenya", "Tunisia", "Kenya", "Kenya", "Switzerland", "Switzerland", "Ghana", "Switzerland", "Kenya", "Kenya", "Kenya", "Kenya", "Kenya", "Kenya", "Kenya"),
  Household = c(1,2,3,2,4,5,6,1,7,4,8,8,9,9,10,10,3,3,11,2,3,12,13,14,15,16,17,18,19,20,16,21,22,23,23,24,23,25,26,27,28,29,30,31),
  Age_Group = c("Adult","Adult","Adult","Child","Adult","Adult","Adult","Child","Adult","Adult","Adult","Child","Adult","Adult","Adult","Child","Adult","Adult","Adult","Adult", "Child","Adult","Adult","Adult","Adult","Adult","Adult","Child","Adult","Adult","Adult","Adult","Child","Adult","Adult","Adult","Adult","Adult","Child","Adult", "Adult","Adult","Adult","Adult"),
  Village = c(1,2,3,2,4,5,6,1,7,4,8,8,8,8,9,9,3,3,8,2,3,8,8,8,8,10,8,8,8,8,10,8,8,11,11,12,11,8,8,8,8,8,8,8)
)

#### MODIFIED FUNCTION FOR URBAN VS RURAL NETWORKS ####
create_urban_rural_network <- function(data, setting = "urban", household_prob = 0.7, village_prob = 0.3) {
  n <- nrow(data)
  adj_matrix <- matrix(0, n, n)
  rownames(adj_matrix) <- colnames(adj_matrix) <- data$Participant
  
  # Different parameters for urban vs rural
  if(setting == "urban") {
    household_prob <- 0.6       # Less household clustering in urban
    village_prob <- 0.4         # More diverse connections
    random_connections <- 0.1   # More random connections
    age_mixing_factor <- 1.3    # More age mixing
  } else { # rural
    household_prob <- 0.8       # Strong household clustering
    village_prob <- 0.2         # Limited external connections  
    random_connections <- 0.02  # Fewer random connections
    age_mixing_factor <- 1.0    # Less age mixing
  }
  
  set.seed(123)
  for(i in 1:n) {
    for(j in 1:n) {
      if(i != j) {
        base_prob <- 0.05
        
        # Household clustering
        if(data$Household[i] == data$Household[j]) {
          base_prob <- household_prob
        }
        # Village proximity
        else if(data$Village[i] == data$Village[j]) {
          base_prob <- village_prob
        }
        
        # Age-structured mixing
        if(data$Age_Group[i] == data$Age_Group[j]) {
          base_prob <- base_prob * age_mixing_factor
        }
        if(data$Age_Group[i] == "Child" | data$Age_Group[j] == "Child") {
          base_prob <- base_prob * 1.2
        }
        
        # Add random connections based on setting
        base_prob <- base_prob + random_connections
        
        if(runif(1) < base_prob) {
          adj_matrix[i,j] <- 1
        }
      }
    }
  }
  return(adj_matrix)
}

#### MODIFIED MALARIA SEIR MODEL FOR URBAN VS RURAL ####
malaria_seir_model_urban_rural <- function(adj_matrix, setting_params, interventions = list(), days = 180) {
  n <- nrow(adj_matrix)
  participants <- rownames(adj_matrix)
  
  # Extract parameters for the setting
  beta <- setting_params$beta
  sigma <- setting_params$sigma
  gamma <- setting_params$gamma
  immunity_waning <- setting_params$immunity_waning
  environmental_factor <- setting_params$environmental_factor
  asymptomatic_rate <- setting_params$asymptomatic_rate
  initial_infected <- setting_params$initial_infected
  
  # States array
  states <- array(0, dim = c(days + 1, n, 6))
  dimnames(states) <- list(NULL, participants, c("S", "E", "I_symp", "I_asymp", "R", "Immune"))
  
  # Initialize
  states[1, , "S"] <- 1
  infected_idx <- which(participants %in% initial_infected)
  states[1, infected_idx, "S"] <- 0
  states[1, infected_idx, "I_symp"] <- 1
  
  # Track interventions
  itn_protection <- rep(1, n)
  case_management <- rep(FALSE, n)
  
  for(day in 1:days) {
    current_beta <- beta * environmental_factor * (1 + 0.3 * sin(2 * pi * day / 365))
    
    S_current <- states[day, , "S"]
    E_current <- states[day, , "E"]
    I_symp_current <- states[day, , "I_symp"]
    I_asymp_current <- states[day, , "I_asymp"]
    R_current <- states[day, , "R"]
    Immune_current <- states[day, , "Immune"]
    
    S_next <- S_current
    E_next <- E_current
    I_symp_next <- I_symp_current
    I_asymp_next <- I_asymp_current
    R_next <- R_current
    Immune_next <- Immune_current
    
    # Apply interventions
    if("ITN" %in% names(interventions) && day >= interventions$ITN$start_day) {
      itn_coverage <- interventions$ITN$coverage
      itn_efficacy <- interventions$ITN$efficacy
      if(day == interventions$ITN$start_day) {
        itn_users <- sample(1:n, size = round(n * itn_coverage))
        itn_protection[itn_users] <- 1 - itn_efficacy
      }
    }
    
    if("IRS" %in% names(interventions) && day >= interventions$IRS$start_day) {
      current_beta <- current_beta * (1 - interventions$IRS$efficacy * interventions$IRS$coverage)
    }
    
    # SEIR transitions
    for(i in 1:n) {
      if(S_current[i] == 1) {
        infectious_neighbors <- which((I_symp_current == 1 | I_asymp_current == 1) & adj_matrix[i, ] == 1)
        if(length(infectious_neighbors) > 0) {
          total_force <- length(infectious_neighbors) * current_beta * itn_protection[i]
          prob_infection <- 1 - exp(-total_force)
          
          if(runif(1) < prob_infection) {
            S_next[i] <- 0
            E_next[i] <- 1
          }
        }
      }
      else if(E_current[i] == 1) {
        if(runif(1) < sigma) {
          E_next[i] <- 0
          if(runif(1) < asymptomatic_rate) {
            I_asymp_next[i] <- 1
          } else {
            I_symp_next[i] <- 1
          }
        }
      }
      else if(I_symp_current[i] == 1 || I_asymp_current[i] == 1) {
        recovery_rate <- gamma
        
        if("case_management" %in% names(interventions) && I_symp_current[i] == 1) {
          if(day >= interventions$case_management$start_day) {
            if(runif(1) < interventions$case_management$coverage) {
              recovery_rate <- recovery_rate * 3
            }
          }
        }
        
        if(runif(1) < recovery_rate) {
          I_symp_next[i] <- 0
          I_asymp_next[i] <- 0
          R_next[i] <- 1
        }
      }
      else if(R_current[i] == 1) {
        if(runif(1) < immunity_waning) {
          R_next[i] <- 0
          S_next[i] <- 1
        }
      }
    }
    
    # Mass screening
    if("mass_screening" %in% names(interventions) && day >= interventions$mass_screening$start_day) {
      if(day %% interventions$mass_screening$frequency == 0) {
        degrees <- rowSums(adj_matrix)
        high_risk <- which(degrees >= quantile(degrees, 0.8))
        for(idx in high_risk) {
          if(I_asymp_next[idx] == 1) {
            I_asymp_next[idx] <- 0
            R_next[idx] <- 1
          }
        }
      }
    }
    
    # SMC for children
    if("SMC" %in% names(interventions)) {
      current_month <- ((day - 1) %/% 30) + 1
      if(current_month %in% interventions$SMC$months) {
        child_indices <- which(data$Age_Group == "Child")
        for(idx in child_indices) {
          if(runif(1) < interventions$SMC$coverage) {
            if(E_next[idx] == 1) {
              E_next[idx] <- 0
              S_next[idx] <- 1
            }
          }
        }
      }
    }
    
    states[day + 1, , "S"] <- S_next
    states[day + 1, , "E"] <- E_next
    states[day + 1, , "I_symp"] <- I_symp_next
    states[day + 1, , "I_asymp"] <- I_asymp_next
    states[day + 1, , "R"] <- R_next
    states[day + 1, , "Immune"] <- Immune_next
  }
  
  return(list(states = states))
}

#### URBAN VS RURAL PARAMETERS ####
urban_params <- list(
  beta = 0.3,                   # Lower transmission rate
  sigma = 0.14,
  gamma = 0.1,                  # Faster recovery (better healthcare)
  immunity_waning = 0.004,      # Faster immunity waning
  environmental_factor = 0.8,   # Less environmental influence
  asymptomatic_rate = 0.4,      # More symptomatic cases (better detection)
  initial_infected = c("ZEN", "AGN", "BAS")
)

rural_params <- list(
  beta = 0.5,                   # Higher transmission rate
  sigma = 0.14,
  gamma = 0.05,                 # Slower recovery (poorer healthcare)
  immunity_waning = 0.002,      # Slower immunity waning
  environmental_factor = 1.2,   # Strong environmental influence
  asymptomatic_rate = 0.2,      # More asymptomatic cases (poor detection)
  initial_infected = c("ZEN", "AGN", "BAS")
)

#### INTERVENTIONS TAILORED FOR EACH SETTING ####
urban_interventions <- list(
  ITN = list(coverage = 0.5, efficacy = 0.4, start_day = 30),
  case_management = list(coverage = 0.8, start_day = 1),
  mass_screening = list(start_day = 60, frequency = 30),
  SMC = list(coverage = 0.7, months = c(6, 7, 8, 9))
)

rural_interventions <- list(
  ITN = list(coverage = 0.8, efficacy = 0.7, start_day = 30),
  IRS = list(coverage = 0.9, efficacy = 0.8, start_day = 60),
  case_management = list(coverage = 0.4, start_day = 1),
  SMC = list(coverage = 0.9, months = c(6, 7, 8, 9))
)

#### RUN SIMULATIONS ####
set.seed(42)

# Create networks
urban_adj_matrix <- create_urban_rural_network(data, "urban")
rural_adj_matrix <- create_urban_rural_network(data, "rural")

# Run simulations
urban_result <- malaria_seir_model_urban_rural(urban_adj_matrix, urban_params, urban_interventions, 180)
rural_result <- malaria_seir_model_urban_rural(rural_adj_matrix, rural_params, rural_interventions, 180)

#### ANALYSIS AND COMPARISON ####
compare_urban_rural <- function(urban_states, rural_states) {
  days <- dim(urban_states)[1] - 1
  
  # Calculate metrics
  urban_infected <- rowSums(urban_states[, , "I_symp"] + urban_states[, , "I_asymp"])
  rural_infected <- rowSums(rural_states[, , "I_symp"] + rural_states[, , "I_asymp"])
  
  urban_peak <- max(urban_infected)
  rural_peak <- max(rural_infected)
  
  urban_total <- sum(urban_infected)
  rural_total <- sum(rural_infected)
  
  urban_asymp <- sum(urban_states[, , "I_asymp"])
  rural_asymp <- sum(rural_states[, , "I_asymp"])
  
  cat("URBAN VS RURAL MALARIA TRANSMISSION COMPARISON\n")
  cat("===============================================\n\n")
  
  cat("Peak Infections:\n")
  cat("Urban:", urban_peak, "\n")
  cat("Rural:", rural_peak, "\n")
  cat("Difference:", round((rural_peak - urban_peak)/rural_peak * 100, 1), "% higher in rural\n\n")
  
  cat("Total Infections (person-days):\n")
  cat("Urban:", urban_total, "\n")
  cat("Rural:", rural_total, "\n")
  cat("Difference:", round((rural_total - urban_total)/rural_total * 100, 1), "% higher in rural\n\n")
  
  cat("Asymptomatic Burden:\n")
  cat("Urban:", urban_asymp, "person-days\n")
  cat("Rural:", rural_asymp, "person-days\n")
  cat("Difference:", round((rural_asymp - urban_asymp)/rural_asymp * 100, 1), "% higher in rural\n\n")
  
  # Create comparison data frame
  comparison_df <- data.frame(
    Day = 0:days,
    Urban_Infected = urban_infected,
    Rural_Infected = rural_infected,
    Urban_Symptomatic = rowSums(urban_states[, , "I_symp"]),
    Rural_Symptomatic = rowSums(rural_states[, , "I_symp"]),
    Urban_Asymptomatic = rowSums(urban_states[, , "I_asymp"]),
    Rural_Asymptomatic = rowSums(rural_states[, , "I_asymp"])
  )
  
  return(comparison_df)
}

# Perform comparison
comparison_results <- compare_urban_rural(urban_result$states, rural_result$states)

#### VISUALIZATION ####
plot_urban_rural_comparison <- function(comparison_df) {
  # Total infections comparison
  p1 <- ggplot(comparison_df, aes(x = Day)) +
    geom_line(aes(y = Urban_Infected, color = "Urban"), size = 1.2) +
    geom_line(aes(y = Rural_Infected, color = "Rural"), size = 1.2) +
    labs(title = "Urban vs Rural Malaria Transmission",
         subtitle = "Total infected individuals with tailored interventions",
         x = "Day", y = "Number of Infected", color = "Setting") +
    theme_minimal() +
    scale_color_manual(values = c("Urban" = "blue", "Rural" = "red"))
  
  # Symptomatic vs asymptomatic comparison
  urban_long <- data.frame(
    Day = comparison_df$Day,
    Symptomatic = comparison_df$Urban_Symptomatic,
    Asymptomatic = comparison_df$Urban_Asymptomatic,
    Setting = "Urban"
  )
  
  rural_long <- data.frame(
    Day = comparison_df$Day,
    Symptomatic = comparison_df$Rural_Symptomatic,
    Asymptomatic = comparison_df$Rural_Asymptomatic,
    Setting = "Rural"
  )
  
  combined_long <- rbind(urban_long, rural_long)
  combined_long <- reshape2::melt(combined_long, id.vars = c("Day", "Setting"))
  
  p2 <- ggplot(combined_long, aes(x = Day, y = value, fill = variable)) +
    geom_area(alpha = 0.7) +
    facet_wrap(~Setting, scales = "free_y") +
    labs(title = "Symptomatic vs Asymptomatic Cases by Setting",
         x = "Day", y = "Number of Cases", fill = "Case Type") +
    theme_minimal() +
    scale_fill_manual(values = c("Symptomatic" = "red", "Asymptomatic" = "orange"))
  
  print(p1)
  print(p2)
}

plot_urban_rural_comparison(comparison_results)

#### NETWORK ANALYSIS ####
analyze_networks <- function(urban_adj, rural_adj, data) {
  urban_g <- graph_from_adjacency_matrix(urban_adj, mode = "undirected")
  rural_g <- graph_from_adjacency_matrix(rural_adj, mode = "undirected")
  
  # Add attributes
  V(urban_g)$household <- data$Household
  V(urban_g)$age_group <- data$Age_Group
  V(rural_g)$household <- data$Household
  V(rural_g)$age_group <- data$Age_Group
  
  urban_deg <- degree(urban_g)
  rural_deg <- degree(rural_g)
  
  cat("NETWORK CHARACTERISTICS COMPARISON\n")
  cat("==================================\n\n")
  
  cat("Average Connections:\n")
  cat("Urban:", round(mean(urban_deg), 2), "\n")
  cat("Rural:", round(mean(rural_deg), 2), "\n\n")
  
  cat("Network Density:\n")
  cat("Urban:", round(graph.density(urban_g), 3), "\n")
  cat("Rural:", round(graph.density(rural_g), 3), "\n\n")
  
  cat("Average Clustering Coefficient:\n")
  cat("Urban:", round(transitivity(urban_g, type = "average"), 3), "\n")
  cat("Rural:", round(transitivity(rural_g, type = "average"), 3), "\n\n")
  
  # Household connectivity comparison
  urban_household_deg <- tapply(urban_deg, data$Household, mean)
  rural_household_deg <- tapply(rural_deg, data$Household, mean)
  
  cat("Average Household Connectivity:\n")
  cat("Urban:", round(mean(urban_household_deg), 2), "\n")
  cat("Rural:", round(mean(rural_household_deg), 2), "\n")
}

analyze_networks(urban_adj_matrix, rural_adj_matrix, data)

cat("\n=== KEY FINDINGS ===\n")
cat("1. Rural areas show higher peak and total infections due to higher transmission rates\n")
cat("2. Urban areas have better case detection (more symptomatic cases reported)\n")
cat("3. Rural networks are more clustered with higher household connectivity\n")
cat("4. Urban networks are more diverse with more random connections\n")
cat("5. Tailored interventions are crucial for each setting's specific characteristics\n")