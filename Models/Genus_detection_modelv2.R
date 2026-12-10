## Baseline model for repeated observations from plant surveys; 
## detection error params vary by genus, no covariates included.

## Needs data for: y.repeat, Nerror, Ngen, Nrep, Nlife
##    genID, durID, lifeID, keep

## Needs inits for root nodes: a.p, b.p, delta
##    Not root nodes to track: pr.abs.err, E.p.all, E.p

## Use 2 classes/categories for duration: short-lived (annuals + biennials) 
## and long-lived (perennials). 
## There are so few biennial species, making it challenging to estimate "biennial"
## effects separately. So, durID = 1 (short-lived) and 2 (long-lived).
## Genera can have multiple durations and lifeforms, so model includes a separate
## duration x lifeform effect.
## Include duration x lifeform effect as an effect that modifies the genus effect 

model{
  # Bernoulli model for repeated observations, to inform detection error 
  # (false absence rate), pr.abs.error
  for(i in 1:Nerror){
    # Repeated observations filtered to observations where "truth" is assumed to 
    # be "present"
    for(r in 1:Nrep){
      # Likelihood for repeat observations
      y.repeat[i,r] ~ dbern(p.repeat[genID[i],durID[i],lifeID[i]])
      # Replicated data for model fit evaluation
      y.rep[i,r] ~ dbern(p.repeat[genID[i],durID[i],lifeID[i]])
      # Predicted observation-level probability of correctly reporting a presence:
      p.rep[i,r] = p.repeat[genID[i],durID[i],lifeID[i]]
    }
  }
  for(g in 1:Ngen){
    for(d in 1:2){ 
      for(f in 1:Nlife){ 
      # Probability of reported presence given true presence = 1 - pr.abs.error
      p.repeat[g,d,f] = 1 - pr.abs.err[g,d,f]
      
      # On logit scale, genus x duration x lifeform prob abs error is expressed as baseline
      # logit-scale genus-level abs error (reference = short duration), modified 
      # by an effect (delta) for duration and lifeform:
      logit(pr.abs.err[g,d,f]) = logit(pr.abs.error[g]) + delta[d,f]
      #add new data that is 1-0 that is keep indicator (if that genus x duration x lifeform occurs)
      #logit(pr.abs.err[g,d,f]) = (logit(pr.abs.error[g]) + delta[d,l])*keep[g,d,f]
        ## KO: If want to use the "keep" option so you can track pr abs errors for observed combos, 
        ## could track pr.abs.track:
        #pr.abs.track[g,d,f] = pr.abs.err[g,d,f]*keep[g,d,f]
    }
    }
    # Prior for genus-level prob of false absence
    pr.abs.error[g] ~ dbeta(a.p, b.p)
  }
  
  #DERIVED QUANTITIES
  #overall detection error rate, expected value across all genera for reference duration x lifeform
  E.p <- a.p/(a.p+b.p)
  
  #Group-level detection errors
  for(d in 1:2){
    for(f in 1:Nlife){
      logit(E.p.all[d,f]) <- logit(E.p) + delta[d,f]
    }
  }
  
  #PRIORS
  #Priors for root nodes describing distribution of genus-level probabilities
  a.p ~ dunif(0, 100)
  b.p ~ dunif(0, 100)
 
  #reference duration x lifeform level:
  delta[1,1] <- 0
  
    for(f in 2:Nlife){
      delta[1,f] ~ dnorm(0, 0.001)
    }
    for(f in 1:Nlife){
      delta[2,f] ~ dnorm(0, 0.001)
    }
}
