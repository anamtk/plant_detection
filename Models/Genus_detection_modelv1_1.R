## Baseline model for repeated observations from plant surveys; 
## detection error params vary by genus, no covariates included.
## Needs data for: y.repeat, Nerror, Ngen, Nrep, 
##    genID, durID, lifeID
## Needs inits for root nodes: a.E, b.E, a.phi, b.phi, delta, 
##    Not root nodes: E.p, phi, pr.abs.error

## Use 2 classes/categories for duration: short-lived (annuals + some biennials) 
## and long-lived (perennials + some biennials). 
## There are so few biennial species, making it challenging to estimate "biennial"
## effects separately. So, durID = 1 (short-lived) and 2 (long-lived).
## Genera are nested in lifeform, and include a separate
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
      y.repeat[i,r] ~ dbern(p.repeat[genID[i],durID[i]])
      # Replicated data for model fit evaluation
      y.rep[i,r] ~ dbern(p.repeat[genID[i],durID[i]])
      # Predicted observation-level probability of correctly reporting a presence:
      p.rep[i,r] = p.repeat[genID[i],durID[i]]
    }
  }
  for(g in 1:Ngen){
    for(d in 1:2){
      # Probability of reported presence given true presence = 1 - pr.abs.error
      p.repeat[g,d] = 1 - pr.abs.err[g,d]
      
      # On logit scale, genus x duration prob abs error is expressed as baseline
      # logit-scale genus-level abs error (reference = short duration), modified 
      # by an effect (delta) for long-lived species:
      logit(pr.abs.err[g,d]) = logit(pr.abs.error[g]) + delta*(d==2)
      
      # Keep track of prob abs error at group-level for each genus-duration group:
      pr.abs.error.grp[g,d] = E.p.all[lifeID[g],d]
    }
    
    # Prior for genus-level prob of false absence modeled hierarchically around 
    # pathway and lifeform:
    pr.abs.error[g] ~ dbeta(a.p[lifeID[g]],
                            b.p[lifeID[g]])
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
}