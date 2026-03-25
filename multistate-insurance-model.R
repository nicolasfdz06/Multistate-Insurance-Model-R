#==========================================#
# Simulating 1000 Markov Jump trajectories #
#==========================================#

# Function to simulate n independent trajectories of the Markov jump process
sim_JMP <- function(n.sim, T, Q, X0, states =1:nrow(Q))
{
  X0 <- as.character(X0) # Initial State conversion to character
  states <- as.character(states) 
  
  lambda <- -diag(Q) # Extract the diagonals (exit rates) of the matrix lambda
  R <- Q / lambda # Convert transition rates into conditional jump probabilities
  diag(R) <- 0 # Removes self-transitions, set them to 0
  R[lambda == 0, ] <- 0   # Set transition probabilities to zero for absorbing states
  
  
  # Function to simulate one trajectory of the jump process
  sim1 <-function()
  {
    XX <- X0  # States visited
    TT <- Tmax <- 0 # TT stores jump times; Tmax stores the current time
    
    # Simulate jumps until the contract time, T, is reached
    while (Tmax < T) 
    {
      Xcur <- tail(XX, 1) # Current state of the process
      indXcur <- which(states == Xcur) # Find the position of the current state in the states vector
      
      if (lambda[indXcur] == 0) break # Stop simulation if the state is absorbing (Dead)
      
      TT <- c(TT, tail(TT, 1) + rexp(1, rate = lambda[indXcur])) # Generate the next jump time 
      XX <- c(XX, sample(states, size = 1, replace = TRUE, prob = R[indXcur, ])) # Simulate the next state using the conditional transition probabilities from the current state
      
      Tmax <- tail(TT, 1) #  Update current time to the latest jump
    }
    
    if (tail(TT, 1) > T) # Remove last jump if it exceeded the time, T
      
    {
      TT <- head (TT, -1) # Remove the last jump time
      XX <- head (XX, -1) # Remove the corresponding state
    }
    
    
    data.frame(t = TT, x = XX) # Return one simulated trajectory
  }
  
  replicate(n = n.sim, expr = sim1(), simplify = FALSE) # Generate n.sim independent trajectories
}




# Simulate 1000 trajectories of the Markov Jump Process over the 10 years

states <- c("H", "S", "PD", "Dead")

# Generator Matrix where all rows sum to 0
Q <- rbind(c(-0.206, 0.2, 0.005, 0.001), # Transition from healthy to each state
           c(0.4, -0.415, 0.01, 0.005), # Transition from sick to each state
           c(0,	0, -0.1, 0.1), # Transition from PD to each state
           c(0,	0, 0, 0)) # Death is an absorbing state

rownames(Q) <- colnames(Q) <- states # Assign state names to the rows and columns of the generator matrix
print(Q) # Display the generator matrix
rowSums(Q) # Check that every row of the generator matrix sums to 0, validity check


set.seed(0) # Fixed the random seed so results are reproducible


res <- sim_JMP(
  n.sim = 1000, # Number of Monte Carlo simulations
  T = 10 , # Time horizon of the contract 
  Q = Q,# Generator matrix defining transition rates
  X0 = "H", # Initial State at time 0
  states = states # Set of possible states
)

length(res) # Check that 1000 trajectories were generated
res[[1]] # Display the first simulated trajectory
res[[100]] # Display another trajectory 


#========#
# Task i #
#========#

# Function returning the state of a simulated trajectory at a given time tt
state_at_time <- function(path, tt)
{
  w <- which(path$t<= tt) # Identify all jumps that occur at or before time tt
  if (length(w) == 0) return(path$x[1]) # If no jump has occurred before tt, the process remains in its initial state
  path$x[max(w)] # Return the state corresponding to the most recent jump before or at time tt
}

times <- 1:10 # Time grids at which the transition probabilities are estimated

# For each simulated trajectory, record the state occupied at time tt
P_hat <- sapply(times, function(tt) {
  xt <- sapply (res, function(path) state_at_time(path, tt))
  prop.table(table(factor(xt, levels = states))) # Estimate transition probabilities over all Monte Carlo Paths
})


P_hat <- t(P_hat) # Transpose the matrix so rows correspond to times and columns to states
colnames(P_hat) <- states # Label column names by state names
rownames(P_hat) <- times # Label rows by time points

P_hat # Display estimated transition probabilities
rowSums(P_hat) # Check that estimated probabilities at each time sum to one 

# Plot the estimated transition probabilities
matplot(times, P_hat, type = "l", lty = 1, lwd = 2,
        col = 1:4,      
        xlab = "Time (years)",
        ylab = "Transition Probability",
        ylim = c(0,1),
        main = "Estimated Transition Probabilities from a Healthy State")

axis(1, at = 1:10)

legend(
  "right",
  legend = colnames(P_hat),
  lty = 1,
  lwd = 2,
  col = 1:4,
  bty ="n")

###########
# Task ii #
###########


# ---- EPV function for eii)

calc_epv <- function(res, delta = 0.04, Tmax = 10,
                     benefit_PD = 25000, benefit_Death = 50000) {
  
  pv_PD <- numeric(length(res)) # Vector storing the pv of the PD benefit for each simulated trajectory
  pv_Death <- numeric(length(res)) # Vector storing the present value of the death benefit for each simulated trajectory 
  
  # Extract the i-th simulated trajectory
  for (i in 1:length(res)) {
    path <- res[[i]]
    
    # Permanent Disablement lump sum 
    w_PD <- which(path$x == "PD") # Identify the index of the jump into the PD state
    if (length(w_PD) == 0) { 
      pv_PD[i] <- 0
    } else {
      t_PD <- path$t[w_PD[1]] # Time of first entry into the PD state
      pv_PD[i] <- if (t_PD <= Tmax) benefit_PD * exp(-delta * t_PD) else 0 # Lump sum paid at entry into PD discounted back to time 0 use the force of interest of 0.04
    }
    
    # Death lump sum 
    w_Death <- which(path$x == "Dead") # Identify the index of the jump into the Death state
    if (length(w_Death) == 0) {
      pv_Death[i] <- 0
    } else {
      t_Death <- path$t[w_Death[1]] # Time of death
      pv_Death[i] <- if (t_Death <= Tmax) benefit_Death * exp(-delta * t_Death) else 0 # Lump sum paid at the time of death discounted to time 0
    }
  }
  
  c(EPV_PD = mean(pv_PD), # Monte Carlo estimate of the expected present value of the permanent disablement benefit
    EPV_Death = mean(pv_Death), # Monte Carlo estimate of the expected present value of the death benefit
    EPV_Total = mean(pv_PD + pv_Death)) # Expected present value of the total lump sum benefits
}

results <- calc_epv(res) # Compute Monte Carlo estimates of expected present value

# Displays results
print(results["EPV_PD"]) 
print(results["EPV_Death"])
print(results["EPV_Total"])


# Second part of Part e(ii): Change transition 0 -> 2 rate to double original #

# Copy original generator matrix
Q_PD_double <- Q

# Double transition rate from Healthy to PD (0.005 to 0.010)
Q_PD_double["H", "PD"] <- 0.010

# Fix diagonal so rows sum to zero
Q_PD_double["H", "H"] <- -sum(Q_PD_double["H", -which(colnames(Q_PD_double) == "H")])

# Check validity - do rows sum up to zero? 
rowSums(Q_PD_double)

# Check the matrix produced
print(Q_PD_double)

# Re-simulate Trajectories
set.seed(0)  # Same seed for fair comparison

res_PD_double <- sim_JMP(
  n.sim = 1000, # Number of trajectories
  T = 10, # Contract Period
  Q = Q_PD_double, # Modified generator matrix with doubles value
  X0 = "H", # Initial state: insured is healthy at time = 0 
  states = states # Set of all possible states
)

results_PD_double <- calc_epv(res_PD_double) # Compute Monte Carlo estimates of expected present value

# Displays results
print(results_PD_double["EPV_PD"])
print(results_PD_double["EPV_Death"])
print(results_PD_double["EPV_Total"])


# Part e(ii): Change transition 0 -> 2 rate to half #

# Copy original generator matrix
Q_PD_half <- Q

# Half transition rate from Healthy to PD (0.005 -> 0.0025)
Q_PD_half["H", "PD"] <- 0.0025

# Fix diagonal so rows sum to zero
Q_PD_half["H", "H"] <- -sum(Q_PD_half["H", -which(colnames(Q_PD_half) == "H")])

# Check validity
rowSums(Q_PD_half)

# Check the matrix produced
print(Q_PD_half)


# Re-simulate Trajectories
set.seed(0)  # Same seed for fair comparison

res_PD_half <- sim_JMP(
  n.sim = 1000,
  T = 10,
  Q = Q_PD_half,
  X0 = "H",
  states = states
)

results_PD_half <- calc_epv(res_PD_half)

#Displays results
print(results_PD_half["EPV_PD"])
print(results_PD_half["EPV_Death"])
print(results_PD_half["EPV_Total"])


# Comparison of sensitivity for PD
comparison_ii_PD <- rbind(
  Original = results,
  Doubled_PD_Rate = results_PD_double,
  Halved_PD_Rate  = results_PD_half
)

comparison_ii_PD

# Part e(ii): Change transition 0 -> 3 rate to double #

# Copy original generator matrix
Q_Death_double <- Q

# Double transition rate from Healthy to Dead
Q_Death_double["H", "Dead"] <- 0.002

# Fix diagonal so rows sum to zero
Q_Death_double["H", "H"] <- -sum(Q_Death_double["H", -which(colnames(Q_Death_double) == "H")])

# Check validity - do rows sum up to zero
rowSums(Q_Death_double)

# Check the matrix produced
print(Q_Death_double)

# Re-simulate Trajectories
set.seed(0)  # Same seed for fair comparison

res_Death_double <- sim_JMP(
  n.sim = 1000,
  T = 10,
  Q = Q_Death_double,
  X0 = "H",
  states = states
)

results_Death_double <- calc_epv(res_Death_double)

print(results_Death_double["EPV_PD"])
print(results_Death_double["EPV_Death"])
print(results_Death_double["EPV_Total"])

# Part e(ii): Change transition 0 -> 3 rate to half #

# Copy original generator matrix
Q_Death_half <- Q

# Half transition rate from Healthy to Dead
Q_Death_half["H", "Dead"] <- 0.0005

# Fix diagonal so rows sum to zero
Q_Death_half["H", "H"] <- -sum(Q_Death_half["H", -which(colnames(Q_Death_half) == "H")])

# Check validity
rowSums(Q_Death_half)

# Check the matrix produced
print(Q_Death_half)

# Re-simulate Trajectories
set.seed(0)  # Same seed for fair comparison

res_Death_half <- sim_JMP(
  n.sim = 1000,
  T = 10,
  Q = Q_Death_half,
  X0 = "H",
  states = states
)

results_Death_half <- calc_epv(res_Death_half)

print(results_Death_half["EPV_PD"])
print(results_Death_half["EPV_Death"])
print(results_Death_half["EPV_Total"])

# Comparison of the sensitivity of the expected present values under different assumptions for Death
comparison_ii_death <- rbind(
  Original = results,
  Doubled_Death_Rate = results_Death_double,
  Halved_Death_Rate  = results_Death_half
)

comparison_ii_death




############
# Task iii #
############ 


# Calculate the expected present value of the sickness continuous stream of payments

calc_epv_sickness <- function(res, delta = 0.04, Tmax = 10, weekly_benefit = 200) {
  
  # Annualize the payment stream (Assuming 52 weeks in the year)
  
  c_val <- weekly_benefit * 52 # Convert weekly sickness benefits into an equivalent annual continuous payment rate
  pv_sick <- numeric(length(res)) # Vector to store the present values of sickness benefits for each simulated trajectory
  
  for (i in 1:length(res)) { 
    path <- res[[i]] # Extract the i-th simulated trajectory
    
    t_vec <- path$t # Vector of jumps for the trajectory 
    x_vec <- path$x # Vector of states visited between jump times
    
    pv_i <- 0 #    
    
    # Each state x_vec[j] applies on interval [t_vec[j], t_next)
    for (j in 1:length(x_vec)) {
      
      t1 <- t_vec[j] # Start time of the interval spent in the state
      t2 <- if (j < length(t_vec)) t_vec[j + 1] else Tmax # End of the interval spent in the current state; either the next jump time or the end of the contract term
      
      t1 <- max(t1, 0) # Ensure the start time is not before time 0
      t2 <- min(t2, Tmax) # Ensure the end time doesn't exceed the contract horizon
      
      if (t2 <= t1) next
      
      if (x_vec[j] == "S") { # If the insured is in the sickness state during time 1 and time 2 accumulate the present value of the continuous benefit stream
        
        pv_i <- pv_i + (c_val / delta) * (exp(-delta * t1) - exp(-delta * t2)) # Present value of the continuous payment stream
      }
    }
    
    pv_sick[i] <- pv_i
  }
  
  c(EPV_Sickness = mean(pv_sick))
}

results_sick <- calc_epv_sickness(res)

print(results_sick["EPV_Sickness"])

epv_sickness_orig <- results_sick["EPV_Sickness"]


# Part e(iii): Change transition 0 -> 1 rate to double #

# Copy original generator matrix
Q_S_double <- Q

# Double transition rate from Healthy to Sick (0.2 -> 0.4)
Q_S_double["H", "S"] <- 0.4

# Fix diagonal so rows sum to zero
Q_S_double["H", "H"] <- -sum(Q_S_double["H", -which(colnames(Q_S_double) == "H")])

# Check validity
rowSums(Q_S_double)

# Check the matrix produced
print(Q_S_double)

# Re-simulate Trajectories
set.seed(0)  # Same seed for fair comparison

res_S_double <- sim_JMP(
  n.sim = 1000,
  T = 10,
  Q = Q_S_double,
  X0 = "H",
  states = states
)

# Re-calculate sickness EPV
epv_sickness_double <- calc_epv_sickness(res_S_double)
print(epv_sickness_double)    



# Part e(iii): Change transition 0 -> 1 rate to half #

# Copy original generator matrix
Q_S_half <- Q

# Half transition rate from Healthy to Sick (0.2 -> 0.1)
Q_S_half["H", "S"] <- 0.1

# Fix diagonal so rows sum to zero
Q_S_half["H", "H"] <- -sum(Q_S_half["H", -which(colnames(Q_S_half) == "H")])

# Check validity
rowSums(Q_S_half)

# Check the matrix produced
print(Q_S_half)

# Re-simulate Trajectories
set.seed(0)  # Same seed for fair comparison

res_S_half <- sim_JMP(
  n.sim = 1000,
  T = 10,
  Q = Q_S_half,
  X0 = "H",
  states = states
)

# Re-calculate sickness EPV
epv_sickness_half <- calc_epv_sickness(res_S_half)
print(epv_sickness_half)    


# Comparison of sensitivity Task eiii)
comparison_iii <- data.frame(
  EPV_Sickness = c(
    Original_H_to_S = as.numeric(epv_sickness_orig),
    Doubled_H_to_S  = as.numeric(epv_sickness_double["EPV_Sickness"]),
    Halved_H_to_S   = as.numeric(epv_sickness_half["EPV_Sickness"])
  )
)

comparison_iii

