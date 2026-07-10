code <- nimble::nimbleCode({


# Process Model

# 15038 cells
for (i in 1:nCell) {

    # log intensity
    XB0[i] <- inprod(B[1:nCovZ], Xz[i,1:nCovZ])
    log(lambda0[i]) <- XB0[i] + spat[i] # residual spatial effect

}


# ---------------------------------------

# Observation Model 1: PO, iNaturalist
# 9386 cells
for (j in 1:nW1) {

  # Make dataset-specific lambda
  lambdaD1[j] <- lambda0[Wcells1[j]] * alpha[1]

  # Observation model
  W1[j] ~ dpois(lambdaD1[j] * E1[j]) # Poisson

  # Effort 
  logit(eff1[j]) <- inprod(A1[1:nCovW1], Xw1[j,1:nCovW1])
  E1[j] <- eff1[j] * S1[j]

  # Prior for X imputation
  for (c in 1:nCovW1) {
    Xw1[j,c] ~ dnorm(0, 1)
  }
      
}

  

# Observation Model 2: DND, Dodd Aquatic
# 133 observations, 1 median visits per site
for (j in 1:nV2) {

  # Make dataset-specific lambda
  lambdaD2[j] <- lambda0[Vcells2[j]] * alpha[2]

  # Observation model
  V2[j] ~ dbern(1-exp(-lambdaD2[j] * p2[j])) # Bernoulli

  # Detection 
  log(p2[j]) <- D2[1] * Xv2[j,1]

  # Prior for X imputation
  Xv2[j, 1] ~ dnorm(0, 1)
}

  

# Observation Model 3: count, SE Stream VES
# 2 observations, 1 median visits per site
for (j in 1:nY3) {

  # Make dataset-specific lambda
  lambdaD3[j] <- lambda0[Ycells3[j]] * alpha[3]

  # Observation model
  Y3[j] ~ dpois(lambdaD3[j] * p3[j]) # Poisson

  # Detection 
  log(p3[j]) <- inprod(C3[1:nCovY3], Xy3[j,1:nCovY3])

  # Prior for X imputation
  for (c in 1:nCovY3) {
    Xy3[j,c] ~ dnorm(0, 1)
  }
}

  

# Observation Model 4: count, Dodd Litterbag
# 133 observations, 9 median visits per site

# Site-level latent state
for (s in 1:nSitesY4) {
  lambdaD4[s] <- lambda0[Yscells4[s]] * alpha[4]
  ND4[s] ~ dpois(lambdaD4[s])
}

# Visit-level observations
for (j in 1:nY4) {

  # Observation model
  Y4[j] ~ dbinom(p4[j], ND4[siteY4[j]]) # N-mixture

  # Detection 
  logit(p4[j]) <- inprod(C4[1:nCovY4], Xy4[j,1:nCovY4])

  # Prior for X imputation
  for (c in 1:nCovY4) {
    Xy4[j,c] ~ dnorm(0, 1)
  }
}

  
# ---------------------------------------
# Process priors
for (a in 1:nCovZ) {
  B[a] ~ dnorm(0,10)
}

# Dataset intercepts
for (a in 1:nD) {
  alpha[a] <- exp(w[a])
  w[a] ~ dnorm(0,1)
}

# Observation priors, PO 1: iNaturalist
for (b in 1:nCovW1) {
  A1[b] ~ dnorm(0,10)
}

# Observation priors, DND 2: Dodd Aquatic
for (b in 1:nCovV2) {
  D2[b] ~ dnorm(0,10)
}

# Observation priors, count 3: SE Stream VES
for (b in 1:nCovY3) {
  C3[b] ~ dnorm(0,10)
}

# Observation priors, count 4: Dodd Litterbag
for (b in 1:nCovY4) {
  C4[b] ~ dnorm(0,10)
}

tau <- 1
spat[1:nCell] ~ dcar_normal(adj[1:L], weights[1:L], num[1:nCell], tau, zero_mean = 1)


})
