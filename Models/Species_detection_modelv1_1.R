## Species model for repeated observations from plant surveys; 
## detection error params vary by species, no covariates included.
## Needs data for: y.repeat, Nerror, Nspp, Ntaxa (all species and anything
## only id'ed to genus level), Ngen, Nrep, 
##    spID, genID, durID, lifeID
## Needs inits for root nodes: a.E, b.E, a.phi, b.phi, delta, 
##    Not root nodes: E.p, phi, pr.abs.error

## Use 2 classes/categories for duration: short-lived (annuals + some biennials) 
## and long-lived (perennials + some biennials). 
## There are so few biennial species, making it challenging to estimate "biennial"
## effects separately. So, durID = 1 (short-lived) and 2 (long-lived).
## with biennial grouped with "short-lived"
## species are nested in lifeform, and include a separate
## duration effect (since many genera contain species with different durations).
## Include duration effect as an effect that modifies the genus effect since
## some genera support species of both duration classes.

model{
  # Bernoulli model for repeated observations, to inform detection error 
  # (false absence rate), pr.abs.error
  for(i in 1:Nerror){
    # Repeated observations filtered to observations where "truth" is assumed to 
    # be "present"
    for(r in 1:Nrep){
      # Likelihood for repeat observations
      y.repeat[i,r] ~ dbern(p.repeat[taxaID[i], durID[i]])
      # Replicated data for model fit evaluation
      y.rep[i,r] ~ dbern(p.repeat[taxaID[i], durID[i]])
      # Predicted observation-level probability of correctly reporting a presence:
      p.rep[i,r] = p.repeat[taxaID[i], durID[i]]
    }
  }
  for(s in 1:Ntaxa){
    for(d in 1:2){
      # Probability of reported presence given true presence = 1 - pr.abs.error
      p.repeat[s,d] = 1 - pr.abs.err[s,d]
      
      # On logit scale, genus x duration prob abs error is expressed as baseline
      # logit-scale genus-level abs error (reference = short duration), modified 
      # by an effect (delta) for long-lived species:
      logit(pr.abs.err[s,d]) = logit.pr.abs.error[s] + delta*(d==2)

      # Keep track of prob abs error at group-level for each species:
      #pr.abs.error.grp[s] = E.p.all[lifeID[s]]
    }
  }
  
  # for(s in 1:Nspp){ #for species with a species ID
  #   #I'm not sure this is correct?
  #   logit.pr.abs.error[s] ~ dnorm(logit.pr.abs.err.genus[genID[s]], tau.genus)
  #   pr.abs.error[s] = ilogit(logit.pr.abs.error[s])
  # }
  # 
  # for(s in (Nspp+1):Ntaxa){ #for species without a species ID
  #   pr.abs.error[s] <- pr.abs.err.genus[genID[s]]
  # }
  
  for(s in 1:Ntaxa){ #for all taxa, including spp
    #I'm not sure this is correct?
    logit.pr.abs.error[s] ~ dnorm(logit.pr.abs.err.genus[genID[s]], tau.genus)
    pr.abs.error.species[s] = ilogit(logit.pr.abs.error[s])
  }
  
  #make sure this is right - this way I won't have to order species in order of whether they have
  #a species ID or not this way
  for(s in 1:Ntaxa){ #set pr.abs.error to be for the genus level if just spp.
    pr.abs.error[s] <- ifelse(to_species == 1, pr.abs.error.species[s], pr.abs.error.genus[genID[s]])
  }
  
  # Prior for genus-level prob of false absence modeled hierarchically around 
  # pathway and lifeform:
  for(g in 1:Ngen){
    pr.abs.err.genus[g] ~ dbeta(a.p[lifeID[g]],
                                b.p[lifeID[g]])
    logit.pr.abs.err.genus[g]= logit(pr.abs.err.genus[g])
  }
  
  # Hierarchical priors for duration-, lifeform-level parameters:
  for(f in 1:Nlife){ #this number could change with increasing number of lifeforms
    # Expected probability of absence error:
    E.p[f] ~ dbeta(a.E, b.E)
    # Precision-type parameter:
    phi[f] ~ dgamma(a.phi,b.phi)
    # Beta-distribution parameters:
    a.p[f] = phi[f]*E.p[f]
    b.p[f] = phi[f]*(1-E.p[f])
    # Functional group level probability for short-lived:
    E.p.all[f,1] = E.p[f]
    # Functional group level probability for long-lived:
    logit(E.p.all[f,2]) = logit(E.p[f]) + delta
  }
  
  # Prior for root nodes, with a.E and b.E truncated at 1:
  a.E ~ dexp(0.1)T(1,)
  b.E ~ dexp(0.1)T(1,)
  a.phi ~ dexp(0.1)
  b.phi ~ dexp(0.1)
  # Prior for duration (long-lived) effect:
  delta ~ dnorm(0,0.001)
  
  #prior for genus-level
  sig.genus ~ dunif(0, 10)
  tau.genus =1/pow(sig.genus, 2)
}