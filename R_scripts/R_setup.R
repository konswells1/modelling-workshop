

#| label: packages-install-load
#| message: false
#| warning: false

# Set CRAN mirror for non-interactive install
options(repos = c(CRAN = "https://cloud.r-project.org"))

# List of required packages
required_packages <- c(
  "ggplot2", "viridis", "tidyverse", "dplyr",
  "deSolve"
)

# Identify missing packages
missing_packages <- required_packages[!(required_packages %in% rownames(installed.packages()))]

# Install missing packages with dependencies
if (length(missing_packages) > 0) {
  suppressWarnings(suppressMessages(
    install.packages(missing_packages, dependencies = TRUE, quiet = TRUE)
  ))
}

# Load all required packages
invisible(lapply(required_packages, function(pkg) {
  suppressWarnings(suppressMessages(
    library(pkg, character.only = TRUE)
  ))
}))


#| label: setup model
#| message: false
#| warning: false
logistic_model <- function(t, state, parameters) {
  with(as.list(c(state, parameters)), {
    dN <- r * N * (1 - N / K)
    return(list(c(dN)))
  })
}


lv_model <- function(t, state, parameters) {
  with(as.list(c(state, parameters)), {
    
    dN <- r * N - a * N * P
    dP <- e * a * N * P - m * P
    
    return(list(c(dN, dP)))
  })
}


sir_model <- function(t, state, parameters) {
  with(as.list(c(state, parameters)), {
    # Transitions
    dS <- -beta * S * I
    dI <-  beta * S * I - gamma * I
    dR <-  gamma * I
    return(list(c(dS, dI, dR)))
  })
}

seir_model <- function(t, state, parameters) {
  with(as.list(c(state, parameters)), {
    N <- S + E + I + R
    # Differential Equations
    dS <- nu * N - beta * S * I - mu * S
    dE <- beta * S * I - (sigma + mu) * E
    dI <- sigma * E - (gamma + mu + alpha) * I
    dR <- gamma * I - mu * R
    return(list(c(dS, dE, dI, dR)))
  })
}

lv_sir_model <- function(t, state, parameters) {
  with(as.list(c(state, parameters)), {
    
    # Total Prey Population
    N_prey <- S + I + R
    
    # Prey Dynamics (Epidemiology + Predation)
    # New births (nu) are added to the Susceptible class
    dS <- nu * N_prey - beta * I * S - mu * S - a_s * S * P
    dI <- beta * I * S - gamma * I - mu * I - a_i * I * P
    dR <- gamma * I - mu * R - a_r * R * P 
    
    # Predator Dynamics (Numerical Response)
    # Predator growth depends on the sum of consumption across all prey states
    dP <- e * (a_s * S + a_i * I + a_r * R) * P - d * P
    
    return(list(c(dS, dI, dR, dP)))
  })
}



#| label: I0-page-7
#| message: false
#| warning: false
N0 <- 50 
ninfect <- 5
n.attribute <- 5 
attribute.names <- c("Ind.ID", "is.S", "is.I", "is.R", "Sex")

Inds0 <- data.frame(matrix(NA, nrow = N0, ncol = n.attribute))
colnames(Inds0) <- attribute.names

# Initialize attributes
Inds0$Ind.ID <- 1:N0
Inds0$is.S <- c(rep(0, ninfect), rep(1, N0 - ninfect))
Inds0$is.I <- c(rep(1, ninfect), rep(0, N0 - ninfect))
Inds0$is.R <- 0
Inds0$Sex  <- ifelse(rbinom(N0, 1, 0.5) == 1, "male", "female")




#| label: IBF-functions-page-7
#| message: false
#| warning: false
Infection.SIR <- function(inds, beta){
  select.S <- which(inds$is.S == 1)
  if(length(select.S) > 0){
    for(i in select.S){
      # Each susceptible has a 'beta' probability of infection
      if(rbinom(1, 1, beta) == 1){
        inds$is.S[i] <- 0
        inds$is.I[i] <- 1
      }
    }     
  }
  return(inds)
}

Recovery.SIR <- function(inds, gamma){
  select.I <- which(inds$is.I == 1)
  if(length(select.I) > 0){
    for(i in select.I){
      if(rbinom(1, 1, gamma) == 1){
        inds$is.I[i] <- 0
        inds$is.R[i] <- 1
      }
    }     
  }
  return(inds)
}


