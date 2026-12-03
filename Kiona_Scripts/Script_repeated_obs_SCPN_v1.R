## Detection error model applied to repeated observations data for all SCPN sites
## combined.

## Notes: (1) Since there is only one genus with both c3 and c4, may want to create
## a unique genus ID for the c3 and for the c4 versions, and thus allow genus
## effects to be nested in lifeform-pathway (with an additive duration effect).
## (2) perhaps since we're incorporating the effect of "cover", then we might not
## need genus-level effects; compare against a simpler model that includes functional 
## group effects and cover effects.

library("mcmcplots")
library("jagsUI")
library("coda")

############################################################
## Step 0: Set simulation options; load and prep data:

nchains = 5
nadapt = 2000
niter = 10000
nburn = 2000
nthin = 5


# nchains = 3
# nadapt = 10
# niter = 100
# nburn = 50
# nthin = 1


## Script based on model applied to PEFO and GLCA data for the "NPS methods" 
## paper, so does not read-in data for all SCPN sites, and thus, does not 
## consider all species and genera across all SCPN sites.

# Data directory:
datadir = "/projects/ogle_lab/common/Projects/NPS_vegetation_modeling/Detection_Error_Project/SCPN_Data/"
# Site names and site IDs (not sure if this is the most up-to-date data):
dat.site = read.csv(paste0(datadir,"site_info_scpn.csv"))

## Note, will need to remake species_info_scpn to reflect application of model(s)
## to all SCPN sites.
# Species info: for each CurrentSpecies, need UseID (1=species level, 
# 2 = genus level, ), genID, durID, and PathID
dat.spp = read.csv(paste0(datadir,"species_info_scpn.csv"))

## Will need to remake genus_info_scpn to reflect application to all SCPN sites.
# Genus info: for each genus, need lifeID
dat.gen = read.csv(paste0(datadir,"genus_info_scpn.csv"))


## Need to make sure reading in repeat observation data for all SCPN sites,
## not just PEFO and GLCA.
# Get data for repeated observations.
# Get for "first" site:
sites = dat.site$site
# AZRU_A_mod_repeatobs.csv
dat.rep = read.csv(paste0(datadir,sites[1],"_mod_repeatobs.csv"))
dat.rep$siteID = 1
dim.rep = c()
dim.rep[1] = dim(dat.rep)[1]
# Now append with remaining sites:
Nsites = length(sites)
for(s in 2:Nsites){
  dat.repX = read.csv(paste0(datadir,sites[s],"_mod_repeatobs.csv"))
  dat.repX$siteID = s
  dim.rep[s] = dim(dat.repX)[1]
  dat.rep = rbind(dat.rep,dat.repX)
}


## Note, when below is applied to data from all SCPN sites, should verify
## that it is creating correct data.
# Only select records for which we can assume that truth = present (i.e. at
# least one person recorded a presence)
y.test = rowSums(dat.rep[,c("presence.rep","presence.reg")])
# grab rows that are associated with a true presence
dat.repX = dat.rep[y.test>0,]
# create data for model:
y.repeated = cbind(dat.repX$presence.rep,dat.repX$presence.reg)


## Again, need to make sure this works for all SCPN sites.
# Create species and genus IDs for observation-level data:
Ntaxa = max(dat.spp$spID)
for(i in 1:Ntaxa){
  dat.repX$spp[dat.repX$CurrentSpecies==dat.spp$Species[i]] = dat.spp$spID[i]
  dat.repX$gen[dat.repX$CurrentSpecies==dat.spp$Species[i]] = dat.spp$genID[i]
  dat.rep$gen[dat.rep$CurrentSpecies==dat.spp$Species[i]] = dat.spp$genID[i]
}

# Maximum number of plots:
maxP = max(dat.rep$Plot.ID)
Nplots = c()
Nyears = c()
# Number of plots and years sampled at each site
for(s in 1:Nsites){
  Nplots[s] = max(dat.rep$Plot.ID[dat.rep$siteID==s])
  Nyears[s] = max(dat.rep$Year.ID[dat.rep$siteID==s])
}
# Total number of genera across all sites:
Ngen = max(dat.gen$GenusID)
pres.dat = dat.rep[,c("presence.rep","presence.reg")]

################################################################################
## Implement the repeated observations / detection error model

# data list for JAGS:
dat = list(Ngen=Ngen, Nerror = nrow(dat.repX), Nrep = 2,
           y.repeat = y.repeated,
           genID = dat.spp$genID, durID = dat.spp$DurID2, pathID = dat.spp$PathID,
           lifeID = dat.gen$lifeID)

# parms to monitor for sampling:
parms = c("deviance","a.p","b.p","a.group","a.cover",
          "pr.abs.error",
          "E.p", "phi",
          "E.p.all", "p.path")

# Run the jags model and monitor how long it takes
start=proc.time()
jm = jags(data = dat,
           parameters.to.save = parms,
           model.file = "Model_repeated_obs_SCPN_cover_v1.R",
           n.chains = nchains,
           n.iter = niter,
           n.burnin = nburn,
           n.thin = nthin,
           modules = c('dic'),
           parallel = TRUE)
end = proc.time()
t0 = end-start
# minutes per chain per 1000 iterations:
min.per.1000.jm = 1000*((t0/60)/niter)/nchains






#### EXTRA code used for implementing the detection error model
#### used in the "NPS methods" paper

# Look at MCMC plots
thin0 = max(1, floor(niter/3000))
#dir0 = "/projects/ogle_lab/users/ko424/Research/NPS_VegetionModeling/Megan_data_models/Updated_models/GLCA_PEFO_models/RepeatedObs/mcmcplots"
#mcmcplot(window(jm$samples,thin=thin0), dir = dir0, parms= parms)
mcmcplot(window(jm$samples,thin=thin0), parms= parms)

caterplot(jm$samples,parms="E.p.all")
caterplot(jm$samples,parms="pr.abs.error",horizontal=FALSE)
caterplot(jm$samples,parms="a.cover")

head(jm$summary)
hist(jm$summary[,"n.eff"])
hist(jm$summary[,"Rhat"])
max(jm$summary[,"Rhat"])

# Summary stats for parameters:
sum0 = jm$summary
# Posterior median for pr.abs.error:
# pr.abs.error[g,d]
pr.abs.error.median = matrix(data=NA,nrow=dat$Ngen,ncol=2)
pr.abs.error.grp.median = matrix(data=NA,nrow=dat$Ngen,ncol=2)
# Duration=1 (short-lived):
pr.abs.error.median[,1] = sum0[paste0("pr.abs.err[",1:dat$Ngen,",1]"),5]
pr.abs.error.grp.median[,1] = sum0[paste0("pr.abs.error.grp[",1:dat$Ngen,",1]"),5]
# Duration=2 (long-lived):
pr.abs.error.median[,2] = sum0[paste0("pr.abs.err[",1:dat$Ngen,",2]"),5]
pr.abs.error.grp.median[,2] = sum0[paste0("pr.abs.error.grp[",1:dat$Ngen,",2]"),5]

# Save state to create inits for future runs
source("MCMCrestart_v2.r")
newinits = initfind(jm$samples)
newinits$variables # list variables
# remove MSE, R2, and deviance (if it is contained in newinits)
newinits = removevars(initsin = newinits, variables=c(1,2,3,6,12,13,14))
state0 = newinits$initials


# Extract pr.abs.error medians for each genus at each ecosite:
dat.gen.link = read.csv(paste0(datadir,"genus_links.csv"))
Nd = length(dat.gen.link$genID)
for(i in 1:Nd){
  # for short-duration
  dat.gen.link$pr.abs.error1[i] = pr.abs.error.median[dat.gen.link$all.genID[i],1]
  # for long-duration
  dat.gen.link$pr.abs.error2[i] = pr.abs.error.median[dat.gen.link$all.genID[i],2]
  # for short-duration
  dat.gen.link$pr.abs.error.grp1[i] = pr.abs.error.grp.median[dat.gen.link$all.genID[i],1]
  # for long-duration
  dat.gen.link$pr.abs.error.grp2[i] = pr.abs.error.grp.median[dat.gen.link$all.genID[i],2]
}
gen.names = read.csv(paste0(datadir,"genus_names.csv"))

save(jm,min.per.1000.jm,sum0,pr.abs.error.median,pr.abs.error.grp.median, dat,
     file = "allparks_jm0_files_v4.RData")
save(state0, file = paste0("allparks_savestate0_v4.RData"))
write.csv(dat.gen.link, file = paste0(datadir,"genus_links_abs_error_v4.csv"))



#############################
### Rerun model with save states from original run, and monitor
### y.rep and p.repeat, to use for model performance evaluation.


load("allparks_savestate0_v4.RData")
inits2 = state0

dat = list(Ngen=Ngen, Nerror = Nerror, Nrep = 2, 
           y.repeat = y.repeated,
           genID = dat.repX$genID, lifeID = life.id, durID = dat.repX$durID,
           pathID = path.id)

# parms to monitor for sampling:
parms2 = c("y.rep","p.repeat","p.rep")

# Run the jags model
jm2 = jags(data = dat,
            parameters.to.save = parms2,
            model.file = "Model_repeated_obs_minimodel_v4.R",
            inits=inits2,
            n.chains = nchains,
            n.iter = niter,
            n.burnin = nburn,
            n.thin = nthin,
            modules = c('dic'),
            parallel = TRUE)

# Save posterior output
save(jm2,dat, file = "allparks_yrep_detection_error.RData")
jm.summary = jm2$summary
jm.coda.rep = window(jm2$samples,start=5000,thin=40)
save(jm.summary,dat, file = "allparks_yrep_detection_error_stats.RData")
save(jm.coda.rep,dat, file = "allparks_yrep_detection_error_coda.RData")
