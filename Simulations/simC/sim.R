# ~/Documents/Cefiderocol/Simulations/sim.R
#
library(Pmetrics)
library(tidyverse)
setwd( "~/Documents/Cefiderocol/Simulations") # ; wd = getwd();

# a) PK only -------
# kpvd = 0.0 (no feedback from PD to PK)
# adjust KFe0; ~10, Cefiderocol will still eliminate (if >10 it will accumulate)
mod001 <- PM_model$new("sim001a.txt")
# b) Adding PD -------
# adjust:
# kpvdr from 0.0 to 0.2 # in (0,1]
# maxkks from 2.5 to 0.525
mod001 <- PM_model$new("sim001b.txt")
# in b, PVD is off the charts for 5% of the population. 
# 5% of Pa-R is also off the charts (Pa-S is killed off <10Hrs, 1 dose)
# c) Limit PVD production, adjust Fe-off as necessary
mod001 <- PM_model$new("sim001c.txt")
# 2026.07.08 
# sim001c was edited for DSL update; d to e, removed "end if",
mod <- PM_model$new(

  pri = list(
    kelim = ab(1.500, 1.700),
    akpvds = ab(0.550, 0.750)
  ),
  cov = list(
    wtmg = interp(),
    cfu0 = interp()
  ),
  sec = function () 
  {
      k12 = 0.0214
      k21 = 0.482
      vol = 0.569
      kfeon = 40
      kfe0 = 10
      maxkfeoff = 100
      feoff50 = 3
      hfeoff = 1.25
      kfeoff = kfeon/kfe0
      cfumax = 10.0^13
      kgs = 0.85
      akgr = 0.6
      kgr = akgr * kgs
      maxkks = 0.525
      amaxkkr = 0.5
      amaxkksfe = 52.5
      maxkkr = amaxkkr * maxkks
      maxkksfe = amaxkksfe * maxkks
      maxkkrfe = amaxkkr * maxkksfe
      cef50s = 0.275
      cef50r = 3.3
      acef50sfe = 0.25
      acef50rfe = 0.25
      cef50sfe = acef50sfe * cef50s
      cef50rfe = acef50rfe * cef50r
      hcefs = 1
      hcefsfe = 1
      hcefr = 1
      hcefrfe = 1
      effs = maxkks/(1 + (cef50s/x[2])^hcefs)
      effsfe = maxkksfe/(1 + (cef50sfe/x[3])^hcefsfe)
      effr = maxkkr/(1 + (cef50r/x[2])^hcefr)
      effrfe = maxkkrfe/(1 + (cef50rfe/x[3])^hcefrfe)
      kks = effs + effsfe
      kkr = effr + effrfe
      kpvdr = 0.25
      kpvds = akpvds * kpvdr
      kepvd = 12.35
    # if (t == 0) { # not mutable ... can't do!
    #  x[5] = 0.975 * 10^cfu0
    #  x[6] = 0.025 * 10^cfu0
    # }
  },
  eqn = function () 
  {
      #if (t == 0) { // x is borrowed, cannot write.
      #  x[5] = 0.975 * 10^cfu0
      #  x[6] = 0.025 * 10^cfu0
      #}
      totalcfu = x[5] + x[6]
      ag = (cfumax - totalcfu)/cfumax
      knats = 0.1
      knatr = 0.2
      if (x[4] > 1e-12) {
        kfeoff = kfeoff + maxkfeoff/(1 + (feoff50/x[4])^hfeoff)
      }
      dX[1] = rateiv[1] - (kelim + k12) * x[1] + k21 * x[2]
      dX[2] = k12 * x[1] - (k21 + kfeon) * x[2] + kfeoff * x[3]
      dX[3] = kfeon * x[2] - kfeoff * x[3]
      dX[4] = kpvds * x[5] + kpvdr * x[6] - kepvd * x[4]
      dX[5] = (ag * kgs - kks - knats) * x[5]
      dX[6] = (ag * kgr - kkr - knatr) * x[6]
  },
  ini = function () {
    X[5] = 0.975 * 10^cfu0
    X[6] = 0.025 * 10^cfu0
  },
  out = function () 
  {
      y[1] = x[4]
      y[2] = x[5]
      y[3] = x[1]
  },
  err = list(
    proportional(1, c(0.0, 0.0, 0.0, 0.0)),
    proportional(1, c(0.0, 0.0, 0.0, 0.0)),
    proportional(1, c(0.0, 0.0, 0.0, 0.0))
  ),
  solver = "TSIT45" # FIX: use stiff solver for 6-order magnitude range
)
# above was cut/pasted; but still required a LOT of editing to make work!!!

#
{ # Same run for each of the above models
  pop001 <- list(
    wt = 1,
    mean = list(ke = 1.6, v = 0.65), # kelim, Akpvds; note: kpvds = Akpvds * kpvdr
    cov = diag(c(0.025, 0.02))
  )
  template001 <- PM_data$new(data = "sim001.csv")
  sim001 <- PM_sim$new(poppar = pop001, data = template001, model = mod,
            include = 1, limits = NA, nsim = 100, predInt = c(0, 96, 0.5))
  # plots:
  sim001$plot(outeq = 1, ylab = "CFDL, blood") # cefiderocol (mg/liter)
  sim001$plot(outeq = 2, ylab = "CFDL, lung") # CFDL in lung (mg)
  sim001$plot(outeq = 3, ylab = "CFDL-Fe, lung") # CFDL-Fe in lung (mg)
  #
  sim001$plot(outeq = 4, ylab = "Pyoverdine") # Pyoverdine (mg)
  sim001$plot(outeq = 5, ylab = "Pa-S") # Pseudomonas Suseceptible (CFU)
  sim001$plot(outeq = 6, ylab = "Pa-R") # Pseudomonas Resistant (CFU)
  # iii <- which(sim001$amt$comp == 2) # lung cefiderocol non-chelated
  # plot(sim001$amt$time[iii], sim001$amt$out[iii], main = "CFDC lung")
  # jjj <- which(sim001$amt$comp == 3) # lung cefiderocol chelated
  # plot(sim001$amt$time[jjj], sim001$amt$out[jjj], main = "CFDC-Fe lung")
  # plot(sim001$amt$time[iii], sim001$amt$out[iii] - sim001$amt$out[jjj], main = "CFDC-Fe lung")
} # Same runs and plots for each of the above models
#
# Need to talk to Cedars group re: 
# 1) PK: Mouse description, dosage, measurements (reasonable?)
# 2) PD: S is killed off very quickly (reasonable?)