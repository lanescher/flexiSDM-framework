code <- nimble::nimbleCode({


# Process Model

# 65937 cells
for (i in 1:nCell) {

    # log intensity
    XB0[i] <- inprod(B[1:nCovZ], Xz[i,1:nCovZ])
    log(lambda0[i]) <- XB0[i] + spat[spatCells[i]] # residual spatial effect

}


# ---------------------------------------

# Observation Model 1: PO, iNaturalist
# 51322 cells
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
# 51322 cells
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

  

# Observation Model 3: PO, MA PO, MD PO, ME PO, NY Atlas, VT PO, WV PO
# 49553 cells
for (j in 1:nW3) {

  # Make dataset-specific lambda
  lambdaD3[j] <- lambda0[Wcells3[j]] * alpha[3]

  # Observation model
  W3[j] ~ dpois(lambdaD3[j] * E3[j]) # Poisson

  # Effort 
  log(eff3[j]) <- inprod(A3[1:nCovW3], Xw3[j,1:nCovW3])
  E3[j] <- eff3[j] * S3[j]

  # Prior for X imputation
  for (c in 1:nCovW3) {
    Xw3[j,c] ~ dnorm(0, 1)
  }
      
}

  

# Observation Model 4: DND, Dodd Aquatic
# 158 observations, 1 median visits per site
for (j in 1:nV4) {

  # Make dataset-specific lambda
  lambdaD4[j] <- lambda0[Vcells4[j]] * alpha[4]

  # Observation model
  V4[j] ~ dbern(1-exp(-lambdaD4[j] * p4[j])) # Bernoulli

  # Detection 
  log(p4[j]) <- D4[1] * Xv4[j,1]

  # Prior for X imputation
  Xv4[j, 1] ~ dnorm(0, 1)
}

  

# Observation Model 5: count, MA VES
# 167 observations, 1 median visits per site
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

  

# Observation Model 6: count, MDMBSS
# 1153 observations, 1 median visits per site
for (j in 1:nY6) {

  # Make dataset-specific lambda
  lambdaD6[j] <- lambda0[Ycells6[j]] * alpha[6]

  # Observation model
  Y6[j] ~ dpois(lambdaD6[j] * p6[j]) # Poisson

  # Detection 
  log(p6[j]) <- inprod(C6[1:nCovY6], Xy6[j,1:nCovY6])

  # Prior for X imputation
  for (c in 1:nCovY6) {
    Xy6[j,c] ~ dnorm(0, 1)
  }
}

  

# Observation Model 7: count, SE Stream VES
# 14 observations, 1 median visits per site
for (j in 1:nY7) {

  # Make dataset-specific lambda
  lambdaD7[j] <- lambda0[Ycells7[j]] * alpha[7]

  # Observation model
  Y7[j] ~ dpois(lambdaD7[j] * p7[j]) # Poisson

  # Detection 
  log(p7[j]) <- inprod(C7[1:nCovY7], Xy7[j,1:nCovY7])

  # Prior for X imputation
  for (c in 1:nCovY7) {
    Xy7[j,c] ~ dnorm(0, 1)
  }
}

  

# Observation Model 8: count, NE Stream VES
# 262 observations, 1 median visits per site
for (j in 1:nY8) {

  # Make dataset-specific lambda
  lambdaD8[j] <- lambda0[Ycells8[j]] * alpha[8]

  # Observation model
  Y8[j] ~ dpois(lambdaD8[j] * p8[j]) # Poisson

  # Detection 
  log(p8[j]) <- inprod(C8[1:nCovY8], Xy8[j,1:nCovY8])

  # Prior for X imputation
  for (c in 1:nCovY8) {
    Xy8[j,c] ~ dnorm(0, 1)
  }
}

  

# Observation Model 9: count, Dodd Litterbag
# 133 observations, 9 median visits per site

# Site-level latent state
for (s in 1:nSitesY9) {
  lambdaD9[s] <- lambda0[Yscells9[s]] * alpha[9]
  ND9[s] ~ dpois(lambdaD9[s])
}

# Visit-level observations
for (j in 1:nY9) {

  # Observation model
  Y9[j] ~ dbinom(p9[j], ND9[siteY9[j]]) # N-mixture

  # Detection 
  logit(p9[j]) <- inprod(C9[1:nCovY9], Xy9[j,1:nCovY9])

  # Prior for X imputation
  for (c in 1:nCovY9) {
    Xy9[j,c] ~ dnorm(0, 1)
  }
}

  

# Observation Model 10: count, Dodd Terrestrial
# 132 observations, 1 median visits per site
for (j in 1:nY10) {

  # Make dataset-specific lambda
  lambdaD10[j] <- lambda0[Ycells10[j]] * alpha[10]

  # Observation model
  Y10[j] ~ dpois(lambdaD10[j] * p10[j]) # Poisson

  # Detection 
  log(p10[j]) <- C10[1] * Xy10[j,1]

  # Prior for X imputation
  Xy10[j, 1] ~ dnorm(0, 1)
}

  

# Observation Model 11: count, Hyde
# 922 observations, 9 median visits per site

# Site-level latent state
for (s in 1:nSitesY11) {
  lambdaD11[s] <- lambda0[Yscells11[s]] * alpha[11]
  ND11[s] ~ dpois(lambdaD11[s])
}

# Visit-level observations
for (j in 1:nY11) {

  # Observation model
  Y11[j] ~ dbinom(p11, ND11[siteY11[j]]) # N-mixture

  
}
# Detection 
logit(p11) <- C11[1] * 1
  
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

# Observation priors, PO 3: MA PO, MD PO, ME PO, NY Atlas, VT PO, WV PO
for (b in 1:nCovW3) {
  A3[b] ~ dnorm(0,10)
}

# Observation priors, DND 4: Dodd Aquatic
for (b in 1:nCovV4) {
  D4[b] ~ dnorm(0,10)
}

# Observation priors, count 5: MA VES
for (b in 1:nCovY5) {
  C5[b] ~ dnorm(0,10)
}

# Observation priors, count 6: MDMBSS
for (b in 1:nCovY6) {
  C6[b] ~ dnorm(0,10)
}

# Observation priors, count 7: SE Stream VES
for (b in 1:nCovY7) {
  C7[b] ~ dnorm(0,10)
}

# Observation priors, count 8: NE Stream VES
for (b in 1:nCovY8) {
  C8[b] ~ dnorm(0,10)
}

# Observation priors, count 9: Dodd Litterbag
for (b in 1:nCovY9) {
  C9[b] ~ dnorm(0,10)
}

# Observation priors, count 10: Dodd Terrestrial
for (b in 1:nCovY10) {
  C10[b] ~ dnorm(0,10)
}

# Observation priors, count 11: Hyde
for (b in 1) {
  C11[b] ~ dnorm(0,10)
}

tau <- 1
spat[1:nSpatCell] ~ dcar_normal(adj[1:L], weights[1:L], num[1:nSpatCell], tau, zero_mean = 1)


})
