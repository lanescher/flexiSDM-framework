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
# 15038 cells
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

  

# Observation Model 2: PO, Museum
# 15038 cells
for (j in 1:nW2) {

  # Make dataset-specific lambda
  lambdaD2[j] <- lambda0[Wcells2[j]] * alpha[2]

  # Observation model
  W2[j] ~ dpois(lambdaD2[j] * E2[j]) # Poisson

  # Effort 
  log(E2[j]) <- A2[1] * Xw2[j,1]

  # Prior for X imputation
  Xw2[j, 1] ~ dnorm(0, 1)
}

  

# Observation Model 3: DND, Dodd Aquatic
# 158 observations, 1 median visits per site
for (j in 1:nV3) {

  # Make dataset-specific lambda
  lambdaD3[j] <- lambda0[Vcells3[j]] * alpha[3]

  # Observation model
  V3[j] ~ dbern(1-exp(-lambdaD3[j] * p3[j])) # Bernoulli

  # Detection 
  log(p3[j]) <- D3[1] * Xv3[j,1]

  # Prior for X imputation
  Xv3[j, 1] ~ dnorm(0, 1)
}

  

# Observation Model 4: count, SE Stream VES
# 34 observations, 1 median visits per site
for (j in 1:nY4) {

  # Make dataset-specific lambda
  lambdaD4[j] <- lambda0[Ycells4[j]] * alpha[4]

  # Observation model
  Y4[j] ~ dpois(lambdaD4[j] * p4[j]) # Poisson

  # Detection 
  log(p4[j]) <- inprod(C4[1:nCovY4], Xy4[j,1:nCovY4])

  # Prior for X imputation
  for (c in 1:nCovY4) {
    Xy4[j,c] ~ dnorm(0, 1)
  }
}

  

# Observation Model 5: count, NE Stream VES
# 22 observations, 1 median visits per site
for (j in 1:nY5) {

  # Make dataset-specific lambda
  lambdaD5[j] <- lambda0[Ycells5[j]] * alpha[5]

  # Observation model
  Y5[j] ~ dpois(lambdaD5[j] * p5[j]) # Poisson

  # Detection 
  log(p5[j]) <- inprod(C5[1:nCovY5], Xy5[j,1:nCovY5])

  # Prior for X imputation
  for (c in 1:nCovY5) {
    Xy5[j,c] ~ dnorm(0, 1)
  }
}

  

# Observation Model 6: count, Dodd Litterbag
# 133 observations, 9 median visits per site

# Site-level latent state
for (s in 1:nSitesY6) {
  lambdaD6[s] <- lambda0[Yscells6[s]] * alpha[6]
  ND6[s] ~ dpois(lambdaD6[s])
}

# Visit-level observations
for (j in 1:nY6) {

  # Observation model
  Y6[j] ~ dbinom(p6[j], ND6[siteY6[j]]) # N-mixture

  # Detection 
  logit(p6[j]) <- inprod(C6[1:nCovY6], Xy6[j,1:nCovY6])

  # Prior for X imputation
  for (c in 1:nCovY6) {
    Xy6[j,c] ~ dnorm(0, 1)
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

# Observation priors, PO 2: Museum
for (b in 1:nCovW2) {
  A2[b] ~ dnorm(0,10)
}

# Observation priors, DND 3: Dodd Aquatic
for (b in 1:nCovV3) {
  D3[b] ~ dnorm(0,10)
}

# Observation priors, count 4: SE Stream VES
for (b in 1:nCovY4) {
  C4[b] ~ dnorm(0,10)
}

# Observation priors, count 5: NE Stream VES
for (b in 1:nCovY5) {
  C5[b] ~ dnorm(0,10)
}

# Observation priors, count 6: Dodd Litterbag
for (b in 1:nCovY6) {
  C6[b] ~ dnorm(0,10)
}

tau <- 1
spat[1:nCell] ~ dcar_normal(adj[1:L], weights[1:L], num[1:nCell], tau, zero_mean = 1)


})
