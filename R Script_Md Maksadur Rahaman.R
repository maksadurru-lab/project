############################################################
# WALLRING MULTINOMIAL LOGIT MODEL
# Apollo Choice Modelling Package
############################################################

# Install Apollo if it is not already installed
if (!requireNamespace("apollo", quietly = TRUE)) {
  install.packages("apollo")
}

library(apollo)

# Clear the workspace
rm(list = ls())

# Initialise Apollo
apollo_initialise()


############################################################
# 1. MODEL CONTROL SETTINGS
############################################################

apollo_control <- list(
  modelName       = "Wallring_MNL",
  modelDescr      = "Simple MNL model in preference space",
  indivID         = "RID",
  outputDirectory = "output",
  panelData       = TRUE,
  nCores          = 1,
  seed            = 13
)


############################################################
# 2. LOAD THE DATA
############################################################

# Replace the file name with the location of your dataset
database <- read.csv(
  "wallring_data.csv",
  header = TRUE,
  stringsAsFactors = FALSE
)

# Inspect the data
head(database)
str(database)
summary(database)


############################################################
# 3. CHECK REQUIRED VARIABLES
############################################################

required_variables <- c(
  "RID",
  "choice",
  "infrastructure_1",
  "infrastructure_2",
  "parking_1",
  "parking_2",
  "safety_car_1",
  "safety_car_2",
  "safety_bike_1",
  "safety_bike_2",
  "costs_1",
  "costs_2"
)

missing_variables <- setdiff(required_variables, names(database))

if (length(missing_variables) > 0) {
  stop(
    paste(
      "The following required variables are missing:",
      paste(missing_variables, collapse = ", ")
    )
  )
}


############################################################
# 4. DESCRIPTIVE CHOICE ANALYSIS
############################################################

number_individuals <- length(unique(database$RID))
number_observations <- nrow(database)

cat("Number of individuals:", number_individuals, "\n")
cat("Number of choice observations:", number_observations, "\n")

choice_frequency <- table(database$choice)
choice_percentage <- prop.table(choice_frequency) * 100

choice_summary <- data.frame(
  Alternative = names(choice_frequency),
  Times_chosen = as.vector(choice_frequency),
  Percentage = round(as.vector(choice_percentage), 2)
)

print(choice_summary)


############################################################
# 5. PARAMETERS TO ESTIMATE
############################################################

apollo_beta <- c(
  asc              = 0,
  b_infrastructure = 0,
  b_parking        = 0,
  b_safety_car     = 0,
  b_safety_bike    = 0,
  b_costs          = 0
)

apollo_fixed <- c()


############################################################
# 6. VALIDATE APOLLO INPUTS
############################################################

apollo_inputs <- apollo_validateInputs()


############################################################
# 7. DEFINE MODEL PROBABILITIES
############################################################

apollo_probabilities <- function(
    apollo_beta,
    apollo_inputs,
    functionality = "estimate") {

  apollo_attach(apollo_beta, apollo_inputs)
  on.exit(apollo_detach(apollo_beta, apollo_inputs))

  P <- list()
  V <- list()

  V[["A"]] <-
    asc +
    b_infrastructure * infrastructure_1 +
    b_parking        * parking_1 +
    b_safety_car     * safety_car_1 +
    b_safety_bike    * safety_bike_1 +
    b_costs          * costs_1

  V[["B"]] <-
    asc +
    b_infrastructure * infrastructure_2 +
    b_parking        * parking_2 +
    b_safety_car     * safety_car_2 +
    b_safety_bike    * safety_bike_2 +
    b_costs          * costs_2

  V[["SQ"]] <- 0

  mnl_settings <- list(
    alternatives = c(
      A  = 1,
      B  = 2,
      SQ = 3
    ),
    avail = list(
      A  = 1,
      B  = 1,
      SQ = 1
    ),
    choiceVar = choice,
    V = V
  )

  P[["model"]] <- apollo_mnl(
    mnl_settings,
    functionality
  )

  P <- apollo_panelProd(
    P,
    apollo_inputs,
    functionality
  )

  P <- apollo_prepareProb(
    P,
    apollo_inputs,
    functionality
  )

  return(P)
}


############################################################
# 8. ESTIMATE THE MODEL
############################################################

estimate_settings <- list(
  estimationRoutine = "bfgs",
  maxIterations = 1000,
  writeIter = FALSE
)

model <- apollo_estimate(
  apollo_beta,
  apollo_fixed,
  apollo_probabilities,
  apollo_inputs,
  estimate_settings = estimate_settings
)


############################################################
# 9. DISPLAY AND SAVE MODEL RESULTS
############################################################

apollo_modelOutput(model)
apollo_saveOutput(model)


############################################################
# 10. EXTRACT COEFFICIENT TABLE
############################################################

estimates <- model$estimate
standard_errors <- model$se
robust_standard_errors <- model$robse

results_table <- data.frame(
  Parameter = names(estimates),
  Estimate = as.numeric(estimates),
  Standard_Error = as.numeric(standard_errors),
  Robust_Standard_Error = as.numeric(robust_standard_errors)
)

results_table$Robust_t_value <-
  results_table$Estimate /
  results_table$Robust_Standard_Error

results_table$Significant_5_percent <-
  abs(results_table$Robust_t_value) >= 1.96

print(results_table)

write.csv(
  results_table,
  file = "output/Wallring_MNL_coefficients.csv",
  row.names = FALSE
)


############################################################
# 11. WILLINGNESS-TO-PAY CALCULATIONS
############################################################

if (estimates["b_costs"] < 0) {

  wtp_results <- data.frame(
    Attribute = c(
      "Infrastructure",
      "Parking",
      "Car safety",
      "Bicycle safety"
    ),
    WTP = c(
      -estimates["b_infrastructure"] / estimates["b_costs"],
      -estimates["b_parking"] / estimates["b_costs"],
      -estimates["b_safety_car"] / estimates["b_costs"],
      -estimates["b_safety_bike"] / estimates["b_costs"]
    )
  )

  print(wtp_results)

  write.csv(
    wtp_results,
    file = "output/Wallring_MNL_WTP.csv",
    row.names = FALSE
  )

} else {
  warning(
    "The cost coefficient is not negative. Interpret WTP carefully."
  )
}


############################################################
# 12. PREDICT CHOICE PROBABILITIES
############################################################

predictions <- apollo_prediction(
  model,
  apollo_probabilities,
  apollo_inputs
)

head(predictions)
print(names(predictions))


############################################################
# 13. SIMPLE COEFFICIENT PLOT
############################################################

plot_results <- subset(
  results_table,
  Parameter != "asc"
)

plot(
  x = plot_results$Estimate,
  y = seq_len(nrow(plot_results)),
  pch = 19,
  yaxt = "n",
  xlab = "Estimated coefficient",
  ylab = "",
  main = "MNL Attribute Coefficients"
)

axis(
  side = 2,
  at = seq_len(nrow(plot_results)),
  labels = plot_results$Parameter,
  las = 1
)

abline(v = 0, lty = 2)


############################################################
# END OF SCRIPT
############################################################
