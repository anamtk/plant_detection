## Species model for repeated observations from plant surveys; 
## detection error params vary by species, no covariates included.

## Needs data for: y.repeat, Nerror, Nrep, Ntaxa, Nlife, Ngen
##    taxaID, durID, lifeID, keep, to_species
## Needs inits for root nodes: a.p, b.p, delta, 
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
      y.repeat[i,r] ~ dbern(p.repeat[taxaID[i], durID[i], lifeID[i]])
      # Replicated data for model fit evaluation
      y.rep[i,r] ~ dbern(p.repeat[taxaID[i], durID[i], lifeID[i]])
      # Predicted observation-level probability of correctly reporting a presence:
      p.rep[i,r] = p.repeat[taxaID[i], durID[i], lifeID[i]]
    }
  }
  for(s in 1:Ntaxa){
    for(d in 1:2){
      for(l in 1:Nlife){
      # Probability of reported presence given true presence = 1 - pr.abs.error
      p.repeat[s,d,l] = 1 - pr.abs.err[s,d,l]
      
      # On logit scale, species x duration x lifeform 
      # prob abs error is expressed as baseline
      # logit-scale species-level abs error modified by a duration x lifeform effect
      # delta:
      logit(pr.abs.err[s,d,l]) = (logit.pr.abs.error[s] + delta[d,l])
      #logit(pr.abs.err[s,d,l]) = (logit.pr.abs.error[s] + delta[d,l])*keep[s,d,l]
    }
    }
  }
  
  for(s in 1:Ntaxa){ #for all taxa, including spp
    logit.pr.abs.error[s] ~ dnorm(logit.pr.abs.err.genus[genID[s]], tau.genus)
    pr.abs.error.species[s] = ilogit(logit.pr.abs.error[s])
  }
  
  #make sure this is right - this way I won't have to order species in order of whether they have
  #a species ID or not this way
  for(s in 1:Ntaxa){ #set pr.abs.error to be for the genus level if just spp.
    pr.abs.error[s] <- ifelse(to_species[s] == 1, 
                              pr.abs.error.species[s], 
                              pr.abs.error.genus[genID[s]])
  }
  
  #THIS IS WAY #2 where I have to order data by whether id to species or not
  # for(s in 1:Nspp){ #for species with a species ID
  #   logit.pr.abs.error[s] ~ dnorm(logit.pr.abs.err.genus[genID[s]], tau.genus)
  #   pr.abs.error[s] = ilogit(logit.pr.abs.error[s])
  # }
  # 
  # for(s in (Nspp+1):Ntaxa){ #for species without a species ID
  #   pr.abs.error[s] <- pr.abs.err.genus[genID[s]]
  # }
  
  # Prior for genus-level prob of false absence modeled hierarchically around 
  # pathway and lifeform:
  for(g in 1:Ngen){
    pr.abs.err.genus[g] ~ dbeta(a.p, b.p)
    logit.pr.abs.err.genus[g]= logit(pr.abs.err.genus[g])
  }
  
  #DERIVED QUANTITIES
  E.p <- a.p/(a.p+b.p)

  #Group-level detection errors
  for(d in 1:2){
    for(l in 1:Nlife){
      logit(E.p.all[d,l]) <- logit(E.p) + delta[d,l]
    }
  }
  
  #PRIORS
  #Priors for genus-level beta parameters
  a.p ~ dunif(0, 100)
  b.p ~ dunif(0, 100)
  
  #baseline level:
  delta[1,1] <- 0
  
  #is this going to break because we hard-set [1,1] above?
  #priors for delta effect for duration x lifeform
  for(d in 1:2){
    for(l in 1:Nlife){
      delta[d,l] ~ dnorm(0, 0.001)
    }
  }
  
}