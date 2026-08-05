# ~/Documents/Cefiderocol/Simulations/sim.R
#
library(Pmetrics)
library(tidyverse)

this_model <- "simD"
setwd( paste("~/Documents/Drug\ Models/Cefiderocol/Simulations/",this_model,sep='')) # ; wd = getwd();

# 2026.07.10 --------------- model D
_mod001 <- PM_model$new(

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
    # 1) Kawaguchi (2021) is tbe most respected model: three compartments.
    # 2) Non-Plasma bound CFDC is about 42.2%, and it seems that ELF concentration
    #.   matches blood, at a ratio of 0.34 ... therefore, we really only need to model
    #.   blood, and multiply by 0.42*0.34 to get the total(t) of {CFDC + CFDC-Fe}
      k12 = 0.0214
      k21 = 0.482
      vol = 0.569
      kfeon = 40
      kfe0 = 10
      kfeoff = kfeon/kfe0
      maxkfeoff = 96.0
      feoff50 = 3
      hfeoff = 3.25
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
      akpvds = 0.6
      kpvds = akpvds * kpvdr
      kepvd = 12.35
      PVD_0 = 10000.0
  },
  eqn = function () 
  {
      totalcfu = x[5] + x[6]
      agrowth = (cfumax - totalcfu)/cfumax
      knats = 0.1
      knatr = 0.2
    #  kfeon = 40
    #  kfe0 = 10
    #  kfeoff = kfeon/kfe0
    #  maxkfeoff = 100
    #  feoff50 = 3
    #  hfeoff = 1.25
      if (x[4] > 1e-12) {
        kfeoff = kfeoff + maxkfeoff/(1 + (feoff50/x[4])^hfeoff)
        # kfeoff = 4.0 + 96.0 / (1.0 + (3.0 / PVD)^1.25)
      }
      dX[1] = rateiv[1] - (kelim + k12) * x[1] + k21 * x[2]
      dX[2] = k12 * x[1] - (k21 + kfeon) * x[2] + kfeoff * x[3]
      dX[3] = kfeon * x[2] - kfeoff * x[3]
      dX[4] = kpvds * x[5] + kpvdr * x[6] - kepvd * x[4]
      dX[5] = (agrowth * kgs - kks - knats) * x[5]
      dX[6] = (agrowth * kgr - kkr - knatr) * x[6]
      
  },
  ini = function () {
    # X[1,2,3] are CFDC = 0.0 
    X[4] = PVD_0
    X[5] = 0.975 * 10^cfu0
    X[6] = 0.025 * 10^cfu0
  },
  out = function () 
  {
      out_5 = 1
      out_6 = 1
      y[1] = x[1] # CFDC_c
      y[2] = x[2] # CFDC_l
      y[3] = x[3] # CFDC_l-Fe
      y[4] = x[4] # PVD
      if (x[5] > 1) # Pa-S
      {
        out_5 = x[5]
      } else {
        out_5 = 1
      }
      y[5] = out_5
      if (x[6] > 1)
      {
        out_6 = x[6] # Pa-R
      }
      y[6] = out_6
  },
  err = list(
    proportional(1, c(0.0, 0.0, 0.0, 0.0)),
    proportional(1, c(0.0, 0.0, 0.0, 0.0)),
    proportional(1, c(0.0, 0.0, 0.0, 0.0)),
    proportional(1, c(0.0, 0.0, 0.0, 0.0)),
    proportional(1, c(0.0, 0.0, 0.0, 0.0)),
    proportional(1, c(0.0, 0.0, 0.0, 0.0))
  ),
  solver = "TSIT45" # FIX: use stiff solver for 6-order magnitude range
)
{# 2026.07.14 --- simD --- Notes:
#  1) Fe chelation is an E50 model on the ratio
#    *** Changed model to make it more resilient to other structural changes ***
#  2) PK is a 1-comp model
#    dose is similar to bacteraemia (not pneumonia)
# Current behavior reflects PVD -> (CFDL/CFDL-Fe) ratio from 10% to 90% chelated,
#   Pa-S is killed faster than Pa-R, PVD production is proportional to Pa ...
#   model displays essential dynamic behavior
# Model structural work todo:
#  3) Kawaguchi (2021) has a 3 comp model, Goutelle (2024) accepts
#     mimic Kawaguchi PK
#  4) PD does NOT have kinetics reflecting the latest two meeting notes/ppt (5&7/26 mtngs)
#     add in appropriate growth/kill dynamics of Pa
#  5) finally, adjust remaining free parameters (PVD production, decay, effect) to display desired dynamics.
#  6) ... for psudomonas (not baceteraemia ... talk to Cedars group about this?)
#
# Kawaguchi, et al https://accp1.onlinelibrary.wiley.com/doi/full/10.1002%2Fjcph.1986
# Goutelle, et al https://academic.oup.com/jac/article/80/3/726/7930698?login=false#supplementary-data
# Sato&Yamawaki https://academic.oup.com/cid/article/69/Supplement_7/S538/5624004?login=false
# Bilal et al (2021) https://link.springer.com/content/pdf/10.1007/s40262-021-01063-5.pdf
#
# Thoughts: 1) Does Pa-S suppress growth of Pa-R in any way? 2) What does a dose cycling
#   model look like? 3) Blood/Lung interface is modeled weakly by a "ratio", that seems
#   fine for normal subjects, but sick subjects will have a delayed source of CFDC in the
#   for of CFDL being restored to EFL via Pa death 4) Does PVD have a localized effect, i.e.
#   Pa-S produced PVD effects Pa-S MUCH more than Pa-R, and vice-versa? 5) ...
#
#
}

_mod001 <- PM_model$new( # PK only: kelim, vol; trough is (1.85, 2.81, 5.01)mg/L, pk is (38.18, 55.09, 57.44)mg/L at 5, 50, and 95%-tile
  pri = list(
    kelim = ab(13,19), # ab(5.0, 11.0),
    vol = ab(0.25, 0.75)
  ),
  # pop001 <- list(
  #  wt = 1,
  #  mean = list(ke = 16, vol = 0.5), # kelim, Akpvds; note: kpvds = Akpvds * kpvdr
  #  cov = diag(c(0.5656854, 0.12))
  # )
  # template <- PM_data$new(data = "sim001.csv")
  # sim001 <- PM_sim$new(poppar = pop001, data = template, model = mod001,
  #          include = 5, limits = NA, nsim = 1000, predInt = c(0, 96, 0.5))
  cov = list(
    wtmg = interp(),
    cfu0 = interp()
  ),
  sec = function () 
  {
    # 1) Kawaguchi (2021) is tbe most respected model: three compartments.
    # 2) Non-Plasma bound CFDC is about 42.2%, and it seems that ELF concentration
    #.   matches blood, at a ratio of 0.34 ... therefore, we really only need to model
    #.   blood, and multiply by 0.42*0.34 to get the total(t) of {CFDC + CFDC-Fe}
      k12 = 0.0214
      k21 = 0.482
      kfeon = 40
      kfe0 = 10
      kfeoff = kfeon/kfe0
      maxkfeoff = 96.0
      feoff50 = 3
      hfeoff = 3.25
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
      x_3 = 0.34 * x[1] * kfeoff/kfeon # x[3] and x[2] follow dx[1]
      x_2 = 0.34 * x[1] * (1.0 - kfeoff/kfeon)
      effs = maxkks/(1 + (cef50s/x_2)^hcefs)
      effsfe = maxkksfe/(1 + (cef50sfe/x_3)^hcefsfe)
      effr = maxkkr/(1 + (cef50r/x_2)^hcefr)
      effrfe = maxkkrfe/(1 + (cef50rfe/x_3)^hcefrfe)
      kks = effs + effsfe
      kkr = effr + effrfe
      kpvdr = 0.25
      akpvds = 0.6
      kpvds = akpvds * kpvdr
      kepvd = 12.35
      PVD_0 = 10000.0 # initial infection
  },
  eqn = function () 
  {
    totalcfu = x[5] + x[6]
    agrowth = (cfumax - totalcfu)/cfumax
    knats = 0.1
    knatr = 2.0 * knats # drug resistant strain is also less viable
    #  kfeon = 40
    #  kfe0 = 10
    #  kfeoff = kfeon/kfe0
    #  maxkfeoff = 32
    #  feoff50 = 3
    #  hfeoff = 1.25
      if (x[4] > 1e-12) {
        #sec: kfeoff = kfeon/kfe0
        kfeoff = kfeoff + maxkfeoff/(1 + (feoff50/x[4])^hfeoff)
        # kfeoff = 4.0 + 96.0 / (1.0 + (3.0 / PVD)^1.25)
        # => kfeoff/kfeon in (4,36)/40 = (0.1,0.9)
      }
    # {CDFL + CDFL-Fe}_lung = 0.34 CDFL_blood
    # desire CDFL/CDFL-Fe in (0.1,0.9) and monotonic increasing w/PVD, i.e. x[4]
    # -> 
      # PK goal:
      # trough is near to but > 2mg/L 90% of the subjects, and > 2 mg/L for 75% of time
      # for all subjects, in response to a 1000mg dose every 8Hrs.
      # 2 gram 2 Hr infusion -> 100 to 120mg/L Pk concentration
      # 1Hr infusion peak is 70% higher than a 3Hr infusion peak
      k_cp = 3.14 * kelim # 2.7 * kelim
      k_pc =  k_cp / 37.5 # k_cp / 15.0
      dX[1] = rateiv[1] - kelim * x[1] - k_cp * x[1] + k_pc * x[7] # drug in blood
      dX[7] =   k_cp * x[1] - k_pc * x[7] # peripheral drug sequester
    #
    # wmy 2026.08.02 :: PK is "good enough" (only kelim and vol are r.v.s)
    # mean = list(ke = 8, vol = 350), w/ab = kelim = ab(5.0, 11.0),
    # vol = ab(300.0, 400.0), and cov = diag(c(3.0, 12.0))
    #
    # PK-PD link -- x[2] and x[3] are in equilibrium, always; and x[2]+x[3] = 0.34 * x[1]
    #  x_3 = 0.34 * x[1] * kfeoff/kfeon
    #  x_2 = 0.34 * x[1] * (1.0 - kfeoff/kfeon)
      dX[2] = 0.0 # k12 * x[1] - (k21 + kfeon) * x[2] + kfeoff * x[3]
      dX[3] = 0.0 # kfeon * x[2] - kfeoff * x[3]
      # PD: PVD, CFU_S and CFU_R
      dX[4] = kpvds * x[5] + kpvdr * x[6] - kepvd * x[4]
      if (x[5] > 10) {
        dX[5] = (agrowth * kgs - kks - knats) * x[5]
      } else {
        dX[5] = -knats * x[5]
      }
      if (x[6] > 10) {
        dX[6] = (agrowth * kgr - kkr - knatr) * x[6]
      } else {
        dX[6] = -knatr * x[6]
      }
  },
  ini = function ()
  {
    # X[1,2,3,7] are CFDC = 0.0 
    x_5 = 0.975 * 10^cfu0
    x_6 = 0.025 * 10^cfu0
    X[4] = 2.0 * (x_5 + 1.4 * x_6) # PVD_0 is reflects cfu_0
    X[5] = x_5
    X[6] = x_6
  },
  out = function () 
  {
      out_5 = 1
      out_6 = 1
      y[1] = x[1]/vol # CFDC_c
      y[2] = x[2] # CFDC_l
      y[3] = x[3] # CFDC_l-Fe
      y[4] = x[4] # PVD
      if (x[5] > 1) # Pa-S
      {
        out_5 = x[5]
      }
      y[5] = out_5
      if (x[6] > 1)
      {
        out_6 = x[6] # Pa-R
      }
      y[6] = out_6
  },
  err = list(
    proportional(1, c(0.0, 0.0, 0.0, 0.0)),
    proportional(1, c(0.0, 0.0, 0.0, 0.0)),
    proportional(1, c(0.0, 0.0, 0.0, 0.0)),
    proportional(1, c(0.0, 0.0, 0.0, 0.0)),
    proportional(1, c(0.0, 0.0, 0.0, 0.0)),
    proportional(1, c(0.0, 0.0, 0.0, 0.0))
  ),
  solver = "TSIT45" # FIX: use stiff solver for 6-order magnitude range
)
# From here forward, keep PK at or tight around it's mean
mod001 <- PM_model$new( # PK fixed. 
  pri = list(
    kelim = ab(15,17), # ab(5.0, 11.0),
    vol = ab(0.485, 0.515)
  ),
  cov = list(
    wtmg = interp(),
    cfu0 = interp()
  ),
  sec = function () 
  {
    #
      cfumax = 10.0^13 # maximal CFU load
      kgs = 0.85 # control growth (no drug): 0.5640 ± 0.0529 per Hr
      akgr = 0.7953901 # May slidedeck
      kgr = akgr * kgs # resistant is less viable: 0.4486 ± 0.0222 per Hr
    # 1) Kawaguchi (2021) is tbe most respected model: three compartments.
    # 2) Non-Plasma bound CFDC is about 42.2%, and it seems that ELF concentration
    #.   matches blood, at a ratio of 0.34 ... therefore, we really only need to model
    #.   blood, and multiply by 0.42*0.34 to get the total(t) of {CFDC + CFDC-Fe}
      # k12 = 0.0214 # don't need these rate constants because
      # k21 = 0.482 # chelated/non-chelated CFDC will be in equilibrium; 
  #    kfeon = 40
  #    kfe0 = 10
  #    kfeoff = kfeon/kfe0
      # if (x[4] > 1e-12) {
      #  x_4 = x[4]
      # } else {
      #  x_4 = 1e-12
      # }
      # kfeoff = kfeoff + maxkfeoff/(1 + (feoff50/x_4)^hfeoff)
        # kfeoff = 4.0 + 96.0 / (1.0 + (3.0 / PVD)^1.25)
        # => kfeoff/kfeon in (4,36)/40 = (0.1,0.9)
  #    maxkfeoff = 96.0 # 30.0
  #    feoff50 = 3
  #    hfeoff = 3.25 # 1.25
    # PK/PD link function:
    # heterogenous exposure, we expect 80-90% efficacy = above respective E50 for wild type
  #    x_3 = 0.34 * x[1] * kfeoff/kfeon # x[3] and x[2] follow dx[1]
  #    x_2 = 0.34 * x[1] * (1.0 - kfeoff/kfeon)
    #
  #    maxkks = 1.0/7.0 # max drug effect should resolve infection in 2 wks
  #    amaxkksfe = 52.5
  #    maxkksfe = amaxkksfe * maxkks
  #    amaxkkr = 0.7
  #    maxkkr = amaxkkr * maxkks
  #    maxkkrfe = amaxkkr * maxkksfe
  #    cef50s = 0.0015 # 0.275 # guesses from May slide deck
  #    cef50r = 0.008 # 3.3
  #    acef50sfe = 0.25
  #    acef50rfe = 0.25
  #    cef50sfe = acef50sfe * cef50s
  #    cef50rfe = acef50rfe * cef50r
  #    hcefs = 1
  #    hcefsfe = 1
  #    hcefr = 1
  #    hcefrfe = 1
  #    effs = maxkks/(1 + (cef50s/x_2)^hcefs)
  #    effsfe = maxkksfe/(1 + (cef50sfe/x_3)^hcefsfe)
  #    effr = maxkkr/(1 + (cef50r/x_2)^hcefr)
  #    effrfe = maxkkrfe/(1 + (cef50rfe/x_3)^hcefrfe)
  #    kks = effs + effsfe
  #    kkr = effr + effrfe
    #
      kpvdr = 0.025
      akpvds = 0.06
      kpvds = akpvds * kpvdr
      kepvd = 12.35
      # PVD_0 = 10000.0 # initial infection
  },
  eqn = function () 
  {
    totalcfu = x[5] + x[6]
    agrowth = (cfumax - totalcfu)/cfumax
    knats = 0.1
    knatr = 0.2
    # 
    # 1) Kawaguchi (2021) is tbe most respected model: three compartments.
    # 2) Non-Plasma bound CFDC is about 42.2%, and it seems that ELF concentration
    #.   matches blood, at a ratio of 0.34 ... therefore, we really only need to model
    #.   blood, and multiply by 0.42*0.34 to get the total(t) of {CFDC + CFDC-Fe}
      # k12 = 0.0214 # don't need these rate constants because
      # k21 = 0.482 # chelated/non-chelated CFDC will be in equilibrium; 
      kfeon = 40
      kfe0 = 10
      maxkfeoff = 96.0 # 30.0
      feoff50 = 3
      hfeoff = 3.25 # 1.25
      kfeoff = kfeon/kfe0
      if (x[4] > 1e-12) {
        kfeoff = kfeoff + maxkfeoff/(1 + (feoff50/x[4])^hfeoff)
      } else {
        kfeoff = kfeoff + maxkfeoff/(1 + (feoff50/1e-12)^hfeoff)
      }
        # kfeoff = 4.0 + 96.0 / (1.0 + (3.0 / PVD)^1.25)
        # => kfeoff/kfeon in (4,36)/40 = (0.1,0.9)
    # PK/PD link function:
    # heterogenous exposure, we expect 80-90% efficacy = above respective E50 for wild type
      x_3 = 0.34 * x[1] * kfeoff/kfeon # x[3] and x[2] follow dx[1]
      x_2 = 0.34 * x[1] * (1.0 - kfeoff/kfeon)
    #
      maxkks = 1.0/7.0 # max drug effect should resolve infection in 2 wks
      amaxkksfe = 52.5
      maxkksfe = amaxkksfe * maxkks
      amaxkkr = 0.7
      maxkkr = amaxkkr * maxkks
      maxkkrfe = amaxkkr * maxkksfe
      cef50s = 0.0015 # 0.275 # guesses from May slide deck
      cef50r = 0.008 # 3.3
      acef50sfe = 0.25
      acef50rfe = 0.25
      cef50sfe = acef50sfe * cef50s
      cef50rfe = acef50rfe * cef50r
      hcefs = 1
      hcefsfe = 1
      hcefr = 1
      hcefrfe = 1
      effs = maxkks/(1 + (cef50s/x_2)^hcefs)
      effsfe = maxkksfe/(1 + (cef50sfe/x_3)^hcefsfe)
      effr = maxkkr/(1 + (cef50r/x_2)^hcefr)
      effrfe = maxkkrfe/(1 + (cef50rfe/x_3)^hcefrfe)
      kks = effs + effsfe
      kkr = effr + effrfe
    # {CDFL + CDFL-Fe}_lung = 0.34 CDFL_blood
    # desire CDFL/CDFL-Fe in (0.1,0.9) and monotonic increasing w/PVD, i.e. x[4]
    # -> 
      # PK goal:
      # trough is near to but > 2mg/L 90% of the subjects, and > 2 mg/L for 75% of time
      # for all subjects, in response to a 1000mg dose every 8Hrs.
      # 2 gram 2 Hr infusion -> 100 to 120mg/L Pk concentration
      # 1Hr infusion peak is 70% higher than a 3Hr infusion peak
      k_cp = 3.14 * kelim # 2.7 * kelim
      k_pc =  k_cp / 37.5 # k_cp / 15.0
      dX[1] = rateiv[1] - kelim * x[1] - k_cp * x[1] + k_pc * x[7] # drug in blood
      dX[7] =   k_cp * x[1] - k_pc * x[7] # peripheral drug sequester
    #
    # PK is "good" 2026.08.03 (only kelim and vol are r.v.s)
    #
    # PK-PD link -- x[2] and x[3] are in equilibrium, always; and x[2]+x[3] = 0.34 * x[1]
    #  x_3 = 0.34 * x[1] * kfeoff/kfeon
    #  x_2 = 0.34 * x[1] * (1.0 - kfeoff/kfeon)
      dX[2] = 0.0 # k12 * x[1] - (k21 + kfeon) * x[2] + kfeoff * x[3]
      dX[3] = 0.0 # kfeon * x[2] - kfeoff * x[3]
    # PD: PVD, CFU_S and CFU_R
    # 1) if exposed, it is above MIC, true=0.008ug/ml, blood=2-4mg/ml
    #   * assume heterogenous exposure
    #   * all we care about is %fT_MIC
    #   * kill has tau approx 1/12, i.e. k_kill_max => 12 (36.8% decay per t=tau)
    # 2) 14 day exposure -> 80-90% resolution
    #   * hetero exposure, unrestrained growth of unexposed p.aero 
    #    overcomes the exposed p.aero 10% of the time.
    #   * may slides give us maximal growth rates
    # 3) heterogenous exposure => (1 - %_~f)k_k(drug): 2 types, first, small enough
    #   that knat or immune systems takes care of it, or second, it becomes an
    #   unresolved infection. 
    perc_efficacy = 0.9
    if (x[5] > 10) {
      dX[5] = (agrowth * kgs - perc_efficacy * kks - knats) * x[5]
    } else {
      dX[5] = -knats * x[5]
    }
    if (x[6] > 10) {
      dX[6] = (agrowth * kgr - perc_efficacy * kkr - knatr) * x[6]
    } else {
      dX[6] = -knatr * x[6]
    }
    dX[4] = kpvds * x[5] + kpvdr * x[6] - kepvd * x[4]
  },
  ini = function ()
  {
    # X[1,2,3,7] are CFDC = 0.0 
    x_5 = 0.975 * 10^cfu0
    x_6 = 0.025 * 10^cfu0
    X[4] = 2.0 * (x_5 + 1.4 * x_6) # PVD_0 reflects cfu_0
    X[5] = x_5
    X[6] = x_6
  },
  out = function () 
  {
      out_5 = 1
      out_6 = 1
      y[1] = x[1]/vol # CFDC_c
      y[2] = x[2] # CFDC_l
      y[3] = x[3] # CFDC_l-Fe
      y[4] = x[4] # PVD
      if (x[5] > 1) # Pa-S
      {
        out_5 = x[5]
      }
      y[5] = out_5
      if (x[6] > 1)
      {
        out_6 = x[6] # Pa-R
      }
      y[6] = out_6
  },
  err = list(
    proportional(1, c(0.0, 0.0, 0.0, 0.0)),
    proportional(1, c(0.0, 0.0, 0.0, 0.0)),
    proportional(1, c(0.0, 0.0, 0.0, 0.0)),
    proportional(1, c(0.0, 0.0, 0.0, 0.0)),
    proportional(1, c(0.0, 0.0, 0.0, 0.0)),
    proportional(1, c(0.0, 0.0, 0.0, 0.0))
  ),
  solver = "TSIT45" # FIX: use stiff solver for 6-order magnitude range
)

{ # Same run for each of the above models
  pop001 <- list(
    wt = 1,
    mean = list(ke = 16, vol = 0.5), # kelim, Akpvds; note: kpvds = Akpvds * kpvdr
    cov = diag(c(0.4472136, 0.0009))
  )
  template <- PM_data$new(data = "sim001.csv")
  sim001 <- PM_sim$new(poppar = pop001, data = template, model = mod001,
            include = 6, limits = NA, nsim = 100, predInt = c(0, 360, 0.5))
  # plots:
  sim001$plot(outeq = 1, ylab = "CFDC, blood", log=F ) # 
  # , ylim = c(0,6), xlim = c(20,40)) # cefiderocol (mg/liter)
  # , ylim = c(30,100), xlim = c(24,34))
  
  sim001$plot(outeq = 2, ylab = "CFDC, lung", log = F) # CFDL in lung (mg)
  sim001$plot(outeq = 3, ylab = "CFDC-Fe, lung", log = F) # CFDL-Fe in lung (mg)
  #
  sim001$plot(outeq = 4, ylab = "Pyoverdine") # Pyoverdine (mg)
  sim001$plot(outeq = 5, ylab = "Pa-S", xlim = c(0,72)) # Pseudomonas Suseceptible (CFU)
  sim001$plot(outeq = 6, ylab = "Pa-R") # Pseudomonas Resistant (CFU)
  # iii <- which(sim001$amt$comp == 2) # lung cefiderocol non-chelated
  # plot(sim001$amt$time[iii], sim001$amt$out[iii], main = "CFDC lung")
  # jjj <- which(sim001$amt$comp == 3) # lung cefiderocol chelated
  # plot(sim001$amt$time[jjj], sim001$amt$out[jjj], main = "CFDC-Fe lung")
  # plot(sim001$amt$time[iii], sim001$amt$out[iii] - sim001$amt$out[jjj], main = "CFDC-Fe lung")
} # Same runs and plots for each of the above models
#
# Need to talk to Cedars group re: 
# 1) PK:
# 2) PD:
