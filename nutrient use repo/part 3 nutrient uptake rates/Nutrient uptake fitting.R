library(brms)
library(pracma)   # for LambertW
library(tidyverse)
library(deSolve) # package with solution methods
#cmdstanr installation via repos = c('https://stan-dev.r-universe.dev', getOption("repos")), 
library(cmdstanr)
#...and one time running install_cmdstan() after loading the library
library(tidybayes)
library(patchwork)
nu_folder <- "./part 3 nutrient uptake rates/"

### SIMULATE nutrient UPTAKE DATA ###

# True parameters
Vmax_true <- 3
Ks_true   <- 15
N         <- 1     # biomass concentration (constant)
R0        <- 20       # starting nutrient concentration

# explicit solution with Lambert W
R_explicit <- function(t, R0, N, Vmax, Ks) {
  arg <- (1/Ks)*exp((R0 + Ks*log(R0) - N*Vmax*t)/Ks)
  Ks * lambertWp(arg)
}

t <- c(0, 1, 4, 6, 12, 24, 48) # hours
R_true <- R_explicit(t, R0, N, Vmax_true, Ks_true)
# add measurement noise
R_obs <- R_true + rnorm(length(R_true), sd = 0.5)

# ODE solver
# parameters 
parms <- c( d = 0, # [/day] 
            rmax = 0, # [/day] 
            gmin = 1.75, # [/day] 
            Vmax = Vmax_true, # [mmolR.m³] 
            k = Ks_true, # [mmolC.m³] 
            R0 = 0, # [/day] 
            D = 0) 


# Model function 
Droop <- function(t, state, params) {
  with (as.list(c(state, params)), { 
    
    # Rate expressions - all in units of [mmolC/m³/day] 
    Growth = N*rmax * (1-gmin/Q)
    Death = N*d
    Ruptake = Vmax * (R/(R+k))
    Quse = rmax * (Q-gmin)
    Radd = D*(R0-R)
    
    # Mass balances [molC/m3/day] 
    dN = Growth - Death 
    dQ = Ruptake - Quse
    dR = Radd - N*Ruptake
    list(c(dN, dQ, dR), total = N*Q)
  }) 
}

# output times 
state0 <- c(N = N, Q = 2, R = R0) 
# solve this model: constant parameters 
out <- ode(y = state0, parms = parms, func = Droop, times = t)%>% # solution
  as_tibble()%>%mutate(across(everything(), as.numeric))%>%expand_grid(iter = 1:10)%>%
  mutate(logR_obs = rnorm(n(), log(R), 0.1), R_obs = exp(logR_obs), R0 = state0["R"], t = time+0.001)

out%>%pivot_longer(c("N", "Q", "R"), names_to = "metric")%>%
  ggplot(aes(x = time, y = value))+
  geom_line()+
  facet_grid(metric~., scales = "free")

########
# BRMS #
########

#cmdstanr function to be implemented in brms
#growth happens as a simple exponential function in time with a measured growth rate
ode_wgrowth_fun <- "
  vector dRdt(real t,
              vector R,
              array[] real theta) {

    real Vmax = theta[1];
    real Ks   = theta[2];
    real N0    = theta[3];   
    real mu    = theta[4];   
    vector[1] dRdt;
    dRdt[1] = -1*N0*exp(mu*t) * Vmax * R[1] / (Ks + R[1]);
    return dRdt;
    }

// Integrate ODEs and prepare output
real Rintegrator(real t, real R0, real Vmax, real Ks, real N0, real mu) {
  vector[1] y0;
  array[4] real alpha;// Parameters
  // Set initial values
  y0[1] = R0;
  // Set parameters
  alpha[1] = Vmax; 
  alpha[2] = Ks;
  alpha[3] = N0;
  alpha[4] = mu;
  // Solve ODEs
  array[1] vector[1] y;   // ODE solution
  y = ode_rk45(dRdt,
                y0, 0, rep_array(t, 1),
                //0.01, 0.01, 100, // tolerances, steps
                alpha); 
  return y[1][1];
}
"


#-----Load main data-----
nufw<- read.csv(paste0(nu_folder, "nutrient_uptake.csv"))%>%as_tibble()%>%
  mutate(observer = ifelse(observer, "T", "F"),
         id = factor(id),
         ploidy = factor(ploidy, labels = c("diploid", "tetraploid")))%>%
  select(c(1:5, 8:10, time, growth, lngrowth, volume))
nufw%>%
  ggplot(aes(x = ploidy, y = lngrowth))+
  stat_halfeye()
nufw%>%
  ggplot(aes(x = ploidy, y = fw.begin))+
  stat_halfeye()
nufwm <- nufw%>%group_by(ploidy)%>%summarise(fw.begin = mean(fw.begin), fw.beginc = mean(fw.begin*volume*0.001))

numed_ <- read.csv(paste0(nu_folder, "NUmedium.csv"))%>%as_tibble()%>%
  mutate(lim_nut = substr(medium, nchar(medium), nchar(medium)),
         dil_m = ifelse(medium == "0.2N", 0.5, 1),
         dil_SO4 = 96.06/SO4,
         id = factor(id),
         ploidy = factor(ploidy, labels = c("diploid", "start", "tetraploid")))


numed_long <- numed_%>%
  rename(SO4_ = SO4)%>%
  mutate(SO4 = as.character(SO4_))%>%
  pivot_longer(c("NO3", "PO4", "SO4"), names_to = "nutrient")%>%
  select(-NO2, -Cl)%>%
  mutate(value = as.numeric(value))



numed_start <- numed_%>%
  filter(as.numeric(id)>112)%>%
  group_by(medium)%>%
  mutate(across(c(7:9), as.numeric),
         real_dil = mean(SO4)/SO4,
         across(c(7:9), ~.*real_dil, .names = "real_{.col}"),         id = factor(id))



numed_start_long <-  numed_%>%
  filter(as.numeric(id)>112)%>%
  mutate(across(c(8:10), as.numeric),
         id = factor(id))%>%
  pivot_longer(cols = c("NO3", "PO4", "SO4"), names_to = "nutrient")%>%
  mutate(ofinterest = ifelse(nutrient == "SO4"| medium == "0.2N" | substr(nutrient, 1, 1) == substr(medium, nchar(medium), nchar(medium)), 1, 0))

#-------check resource concentrations and rescale-----
numed_start%>%ggplot(aes(x = rep, y = NO3))+
  geom_point()+
  geom_point(aes(y = PO4), color = "red")+
  geom_point(aes(y = SO4), color = "blue")+
  facet_wrap("medium", scales = "free_y")

#-----model dilution-----
nu_dilf <- bf(value ~ dil_m*(1+dil) * c,
   dil ~ 0 + (1|id),
   nlf(c ~ exp(logc)),
   logc ~ 0+nutrient:medium,
   nl = T)

get_prior(nu_dilf, data = numed_start_long)

nu_dilp <- c(
  set_prior("normal(1, 1)", class = "b", nlpar = "logc"),
  set_prior("cauchy(0, 0.05)", class = "sd", nlpar = "dil"),
  set_prior("cauchy(0, 2)", class = "sigma"))

nu_dilm <- brm(formula = nu_dilf,
               data = numed_start_long,
               prior = nu_dilp,
               backend = "cmdstanr",
               chains = 4, cores = 4, iter = 4000)

#plot(nu_dilm)
summary(nu_dilm)
nu_dilm$fit
pp_check(nu_dilm)


numed_start_est <- numed_start_long%>%select(nutrient, medium, id, ofinterest)%>%unique()%>%
  mutate(dil_m = 1)%>%
  filter(ofinterest == 1)%>%
  add_epred_draws(nu_dilm, nlpar = "c")%>%
  ungroup()
numed_start_est%>%
  ggplot(aes(x = .epred, y = medium, color = nutrient))+
  stat_halfeye(alpha = 0.5, normalize = "panels", aes(fill = nutrient))+
  geom_jitter(data = numed_start_long%>%filter(ofinterest==1), aes(x = value, y = medium), width = 0, height = 0.2)+
  labs(title = "estimated real concentration", x = "concentration (mg/l)")
ggsave(paste0(nu_folder, "figs/startmedium_dilution.png"))


numed_start_long%>%select(medium, id, rep, dil_m)%>%unique()%>%
  mutate(nutrient = "SO4")%>%
  add_epred_draws(nu_dilm, nlpar = "dil")%>%
  ggplot(aes(x = .epred, y = rep))+
  stat_pointinterval()+
  labs(title = "estimated dilution", x = "dilution factor")+
  facet_grid( medium~., scales = "free")



#-----model uptake data with censoring-----
#extract median of posterior start concentration
mR0 <- numed_start_est%>%group_by(nutrient, medium)%>%
  summarize(median_R0 = median(.epred), sd_R0 = sd(.epred))%>%
  ungroup()
mR0 <- numed_start%>%
  select(id, medium, rep, real_NO3, real_PO4, dilution)%>%
  pivot_longer(c("real_NO3", "real_PO4"), names_to = "nutrient", names_prefix = "real_", values_to = "R0")%>%
  group_by(nutrient, medium)%>%
  summarize(mean_R0 = mean(R0*dilution), sd_R0 = sd(R0*dilution))%>%
  ungroup()%>%
  mutate(ofinterest = ifelse(medium == "0.2N" | substr(nutrient, 1, 1) == substr(medium, nchar(medium), nchar(medium)), 1, 0))


numed_c <- numed_long%>%
  mutate(ofinterest = ifelse(medium == "0.2N" | substr(nutrient, 1, 1) == substr(medium, nchar(medium), nchar(medium)), 1, 0))%>%
  filter(ofinterest == 1, nutrient != "SO4", ploidy != "start")%>%
  left_join(nufw%>%select(id, lngrowth, fw.begin, volume, observer), by = "id")%>%
  left_join(mR0, by = c("nutrient", "medium"))%>%
  rename(R0 = mean_R0)%>%
  #convert start fw to a concentration to allign with Monod uptake response
  mutate(ploidy = factor(ploidy),
         R_obs_ = ifelse(is.na(value), 0.2, value),
         censored = ifelse(is.na(value), -1, 0),
         R_obs = R_obs_*dil_SO4,
         time = 1,
         logRobs = log(R_obs),
         fw.beginc = fw.begin*volume*0.001)%>%
  left_join(Q_weights%>%filter(condition == "pretreatment")%>%
              group_by(ploidy)%>%
              summarise(p_dw = mean(p_dw)))


numed_c%>%
  ggplot(aes(x = censored, y = R_obs, color = ploidy))+
  geom_jitter(width = 0.1, height = 0)+
  facet_wrap("medium", scales = "free")


nuc_f <- bf(
  log(R_obs) | cens(censored) ~ log(Rintegrator(time, R0, Vmax, Ks, fw.beginc*p_dw, lngrowth)),
  nlf(Vmax ~ exp(logVmax)),
  nlf(Ks ~ exp(logKs)),
  logVmax + logKs ~ 0+ploidy:nutrient,
  nl = TRUE)



get_prior(nuc_f, data = numed_c)
nuc_p <- c(
  set_prior("normal(0, 3)", nlpar = "logVmax"),
  set_prior("normal(0.6, 1)", nlpar = "logKs"),
  set_prior("cauchy(0, 1)", class = "sigma"))

nuc_m <- brm(
  formula = nuc_f,
  data = numed_c,
  prior = nuc_p,
  stanvars = stanvar(scode = ode_wgrowth_fun, block = "functions"),
  cores = 4,
  chains = 4,
  iter = 4000)
save(nuc_m, file = paste0(nu_folder, "models/nu_censoring"))
load(paste0(nu_folder, "models/nu_censoring"))

expose_functions(nuc_m, vectorize = TRUE)
pp_check(nuc_m)
nuc_m$fit

numed_c%>%
  add_epred_draws(nuc_m)%>%
  ungroup()%>%
  ggplot(aes(x = exp(.epred), y = medium))+
  stat_halfeye(alpha = 0.5, aes(color = ploidy, fill = ploidy), normalize = "xy")+
  geom_jitter(data = numed_c, aes(x = R_obs,  color = ploidy, fill = ploidy), width = 0, height = 0.2)+
  geom_point(data = mR0%>%filter(nutrient != "SO4", ofinterest == 1)%>%mutate(ploidy = "start"), aes(x = mean_R0), size = 3)+
  geom_vline(aes(xintercept = 0.2), linetype = 2, color = "red")+
  facet_grid(nutrient~., scales = "free")

numed_c_est <- numed_c%>%
  select(medium, ploidy, nutrient, p_dw)%>%unique()%>%
  mutate(lngrowth = 0, time = 1)%>%
  left_join(nufwm, by = "ploidy")%>%
  expand_grid(logR0 = (-4:40/8))%>%
  mutate(R0 = exp(logR0))%>%
  add_epred_draws(nuc_m)%>%
  ungroup()%>%
  mutate(.epred = pmax(log(0.2), .epred))
(fitfig <- numed_c_est%>%
  ggplot(aes(x = R0, y = exp(.epred), color = ploidy, fill = ploidy))+
  stat_lineribbon(.width = c(0.92), alpha = 0.25)+
  geom_point(data = numed_c, aes(x = R0, y = R_obs))+
  geom_abline(intercept = 0, slope = 1, linetype = 2)+
  facet_grid(nutrient~., scales = "free")+
  scale_x_continuous(transform = "log", breaks = c(0, 0.2, 2.5, 20, 150))+
  scale_y_continuous(transform = "log", breaks = c(0, 0.2, 2.5, 20, 150))+
  scale_color_brewer(palette = "Dark2") +
  scale_fill_brewer(palette = "Dark2") +
  labs(
    title    = "External nutrient depletion by uptake",
    y        = bquote(R[end]~~(mg/l)),
    x        = bquote(R[start]~~(mg/l))
  ) +
  theme_bw(base_size = 12) +
  theme(legend.position = "bottom",
    strip.background = element_rect(fill = "grey95", color = "grey80")
  ))


ggsave(paste0(nu_folder, "figs/nu_fit.png"))
ggsave(paste0(nu_folder, "figs/nu_fit.pdf"))

numed_c_est_V <- numed_c%>%
  filter(ploidy != "start")%>%
  select(nutrient, ploidy, p_dw)%>%unique()%>%
  mutate(time = 1, lngrowth = 0, fw.begin = 1, fw.beginc = 0.05, R0 = 50)%>%
  add_epred_draws(nuc_m, nlpar = "Vmax")
(nu_figV <- numed_c_est_V%>%
    ggplot(aes(x = nutrient, y = .epred, color = ploidy, fill = ploidy))+
    geom_violin(quantiles = c(0.09, 0.5, 0.91), quantile.linetype = 1, quantile.linewidth = 1, 
                position = position_dodge(0.8), 
                alpha = 0.3)+
    #stat_halfeye(alpha = 0.5, .width = 0.82, size = 8)+
    labs(y = bquote(V[max]~~(mg/(g%*%d))),
         x = "")+
    scale_color_brewer(palette = "Dark2") +
    scale_fill_brewer(palette = "Dark2") +
    theme_bw(base_size = 12) +
    theme(legend.position = "bottom",
          strip.background = element_rect(fill = "grey95", color = "grey80")
    ))

  
numed_c_est_Ks <- numed_c%>%
  filter(ploidy != "start")%>%
  select(ploidy, nutrient, p_dw)%>%unique()%>%
  mutate(time = 1, lngrowth = 0, fw.begin = 1, fw.beginc = 0.05, R0 = 50)%>%
  add_epred_draws(nuc_m, nlpar = "Ks")
(nu_figKs <- numed_c_est_Ks%>%
    ggplot(aes(x = nutrient, y = .epred, color = ploidy, fill = ploidy))+
    #stat_halfeye(alpha = 0.5, .width = 0.82, size = 8)+
    geom_violin(quantiles = c(0.09, 0.5, 0.91), quantile.linetype = 1, quantile.linewidth = 1, 
                position = position_dodge(width = 0.8), 
                alpha = 0.3)+
    labs(y = bquote(K[s]~~(mg/g)),
         x = "")+
    scale_color_brewer(palette = "Dark2") +
    scale_fill_brewer(palette = "Dark2") +
    theme_bw(base_size = 12) +
    theme(legend.position = "bottom",
          strip.background = element_rect(fill = "grey95", color = "grey80")
    ))

nu_figV + nu_figKs+ 
  plot_layout(axes = "collect", guides = "collect")+
  plot_annotation(title = "Estimated Monod nutrient uptake parameters", tag_levels = "A") &
  theme(legend.position = "bottom")
ggsave(paste0(nu_folder, "figs/Monod.png"))
ggsave(paste0(nu_folder, "figs/Monod.pdf"))

#save Vmax and Ks posterior
VK_c_est <- numed_c_est_V%>%
  rename(Vmax = .epred)%>%
  inner_join(numed_c_est_Ks%>%
               rename(Ks = .epred))
save(VK_c_est, file = paste0(nu_folder, "VK_posterior_estimation.rda"))

VK_c_est%>%
  slice_sample(n = 10000)%>%
  ggplot(aes(x = Ks, y = Vmax, color = ploidy))+
  geom_point(alpha = 0.05)+
  labs(title = bquote(posterior~correlation~K[s]-V[max])  , x = bquote(K[s]~~(mg/g)), y = bquote(V[max]~~(mg/(g%*%d))))+
  facet_wrap("nutrient")+
  guides(colour = guide_legend(override.aes = list(alpha = 1)))+
  theme(legend)
ggsave(filename = paste0(nu_folder, "figs/VKcorrelation.png"))
ggsave(filename = paste0(nu_folder, "figs/VKcorrelation.pdf"))

#-----without 0.005N-----
numed_c%>%group_by(medium, ploidy, nutrient)%>%
  summarize(count = n(), censored = -sum(censored), R0 = mean(R0))

nuc2_f <- bf(
  log(R_obs) | cens(censored) ~ log(Rintegrator(time, R0, Vmax, Ks, fw.beginc*p_dw, lngrowth)),
  nlf(Vmax ~ exp(logVmax)),
  nlf(Ks ~ exp(logKs)),
  logVmax + logKs ~ 0+ploidy:nutrient,
  #obs ~ 0 + (1|observer),
  nl = TRUE)



get_prior(nuc2_f, data = numed_c)
nuc2_p <- c(
  set_prior("normal(0, 3)", nlpar = "logVmax"),
  set_prior("normal(0, 3)", nlpar = "logKs"),
  #set_prior("cauchy(0, 0.2)", class = "sd" , nlpar = "obs"),
  set_prior("cauchy(0, 1)", class = "sigma"))

nuc2_m <- brm(
  formula = nuc2_f,
  data = numed_c%>%filter(medium != "0.005N"),
  prior = nuc2_p,
  stanvars = stanvar(scode = ode_wgrowth_fun, block = "functions"),
  cores = 4,
  chains = 4,
  iter = 4000,
  #backend="cmdstanr", 
  silent = 0)
save(nuc2_m, file = paste0(nu_folder, "models/nu_censoring_2"))
load(paste0(nu_folder, "models/nu_censoring_2"))

expose_functions(nuc2_m, vectorize = TRUE)
pp_check(nuc2_m)
nuc2_m$fit

numed_c%>%
  add_epred_draws(nuc2_m)%>%
  ungroup()%>%
  ggplot(aes(x = exp(.epred), y = medium))+
  stat_halfeye(alpha = 0.5, aes(color = ploidy, fill = ploidy), normalize = "xy")+
  geom_jitter(data = numed_c, aes(x = R_obs,  color = ploidy, fill = ploidy), width = 0, height = 0.2)+
  geom_point(data = mR0%>%filter(nutrient != "SO4", ofinterest == 1)%>%mutate(ploidy = "start"), aes(x = mean_R0), size = 3)+
  geom_vline(aes(xintercept = 0.2), linetype = 2, color = "red")+
  facet_grid(nutrient~., scales = "free")

numed_c_est2 <- numed_c%>%
  select(medium, ploidy, nutrient, p_dw)%>%unique()%>%
  mutate(lngrowth = 0, time = 1)%>%
  left_join(nufwm, by = "ploidy")%>%
  expand_grid(logR0 = (-4:40/8))%>%
  mutate(R0 = exp(logR0))%>%
  add_epred_draws(nuc2_m)%>%
  ungroup()%>%
  mutate(.epred = pmax(log(0.2), .epred))
(fitfig2 <- numed_c_est2%>%
  ggplot(aes(x = R0, y = exp(.epred), color = ploidy, fill = ploidy))+
  stat_lineribbon(.width = c(0.92), alpha = 0.25)+
  geom_point(data = numed_c, aes(x = R0, y = R_obs))+
  geom_abline(intercept = 0, slope = 1, linetype = 2)+
  facet_grid(nutrient~., scales = "free")+
  scale_x_continuous(transform = "log", breaks = c(0, 0.2, 2.5, 20, 150))+
  scale_y_continuous(transform = "log", breaks = c(0, 0.2, 2.5, 20, 150))+
  scale_color_brewer(palette = "Dark2") +
  scale_fill_brewer(palette = "Dark2") +
  labs(
    y        = bquote(R[end]~~(mg/l)),
    x        = bquote(R[start]~~(mg/l)),
    title = "without 0.005N"
  ) +
  theme_bw(base_size = 12) +
  theme(legend.position = "bottom",
        strip.background = element_rect(fill = "grey95", color = "grey80")
  ))

ggsave(paste0(nu_folder, "figs/nu_fit2.png"))
ggsave(paste0(nu_folder, "figs/nu_fit2.pdf"))

numed_c_est2_V <- numed_c%>%
  filter(ploidy != "start")%>%
  select(nutrient, ploidy, p_dw)%>%unique()%>%
  mutate(time = 1, lngrowth = 0, fw.begin = 1, fw.beginc = 0.05, R0 = 50)%>%
  add_epred_draws(nuc2_m, nlpar = "Vmax")
(nu_figV2 <- numed_c_est2_V%>%
    ggplot(aes(x = nutrient, y = .epred, color = ploidy, fill = ploidy))+
    geom_violin(quantiles = c(0.09, 0.5, 0.91), quantile.linetype = 1, quantile.linewidth = 1, 
                position = position_dodge(0.8), 
                alpha = 0.3)+
    #stat_halfeye(alpha = 0.5, .width = 0.82, size = 8)+
    labs(title = "without 0.005N",
         y = bquote(V[max]~~(mg/(g%*%d))),
         x = "")+
    scale_color_brewer(palette = "Dark2") +
    scale_fill_brewer(palette = "Dark2") +
    theme_bw(base_size = 12) +
    theme(legend.position = "bottom",
          strip.background = element_rect(fill = "grey95", color = "grey80")
    ))


numed_c_est2_Ks <- numed_c%>%
  filter(ploidy != "start")%>%
  select(ploidy, nutrient, p_dw)%>%unique()%>%
  mutate(time = 1, lngrowth = 0, fw.begin = 1, fw.beginc = 0.05, R0 = 50)%>%
  add_epred_draws(nuc2_m, nlpar = "Ks")
(nu_figKs2 <- numed_c_est2_Ks%>%
    ggplot(aes(x = nutrient, y = .epred, color = ploidy, fill = ploidy))+
    #stat_halfeye(alpha = 0.5, .width = 0.82, size = 8)+
    geom_violin(quantiles = c(0.09, 0.5, 0.91), quantile.linetype = 1, quantile.linewidth = 1, 
                position = position_dodge(width = 0.8), 
                alpha = 0.3)+
    labs(y = bquote(K[s]~~(mg/g)),
         x = "",
         title = "without 0.005N")+
    scale_color_brewer(palette = "Dark2") +
    scale_fill_brewer(palette = "Dark2") +
    theme_bw(base_size = 12) +
    theme(legend.position = "bottom",
          strip.background = element_rect(fill = "grey95", color = "grey80")
    ))

nu_figV2 + nu_figKs2+ 
  plot_layout(axes = "collect", guides = "collect")+
  plot_annotation(title = "estimated Monod nutrient uptake parameters", tag_levels = "A") &
  theme(legend.position = "bottom")
ggsave(paste0(nu_folder, "figs/Monod2.png"))
ggsave(paste0(nu_folder, "figs/Monod2.pdf"))



nu_figV + nu_figV2+ 
  plot_layout(axes = "collect", guides = "collect")+
  plot_annotation(title = "estimated Monod nutrient uptake parameters", tag_levels = "A") &
  theme(legend.position = "bottom")

nu_figKs + nu_figKs2+ 
  plot_layout(axes = "collect", guides = "collect")+
  plot_annotation(title = "estimated Monod nutrient uptake parameters", tag_levels = "A") &
  theme(legend.position = "bottom")


#save Vmax and Ks posterior
VK_c_est2 <- numed_c_est2_V%>%
  rename(Vmax = .epred)%>%
  inner_join(numed_c_est2_Ks%>%
               rename(Ks = .epred))
save(VK_c_est2, file = paste0(nu_folder, "VK_posterior_estimation2.rda"))


#without 0.02N
nuc3_m <- brm(
  formula = nuc_f,
  data = numed_c%>%filter(medium != "0.02N"),
  prior = nuc_p,
  stanvars = stanvar(scode = ode_wgrowth_fun, block = "functions"),
  cores = 4,
  chains = 4,
  iter = 4000)
  #backend="cmdstanr")
save(nuc3_m, file = paste0(nu_folder, "models/nu_censoring_3"))
load(paste0(nu_folder, "models/nu_censoring_3"))

expose_functions(nuc3_m, vectorize = TRUE)
pp_check(nuc3_m)
nuc3_m$fit


numed_c_est3 <- numed_c%>%
  select(medium, ploidy, nutrient, p_dw)%>%unique()%>%
  mutate(lngrowth = 0, time = 1)%>%
  left_join(nufwm, by = "ploidy")%>%
  expand_grid(logR0 = (-4:40/8))%>%
  mutate(R0 = exp(logR0))%>%
  add_epred_draws(nuc3_m)%>%
  ungroup()%>%
  mutate(.epred = pmax(log(0.2), .epred))
(fitfig3 <- numed_c_est3%>%
  ggplot(aes(x = R0, y = exp(.epred), color = ploidy, fill = ploidy))+
  stat_lineribbon(.width = c(0.92), alpha = 0.25)+
  geom_point(data = numed_c, aes(x = R0, y = R_obs))+
  geom_abline(intercept = 0, slope = 1, linetype = 2)+
  facet_grid(nutrient~., scales = "free")+
  scale_x_continuous(transform = "log", breaks = c(0, 0.2, 2.5, 20, 150))+
  scale_y_continuous(transform = "log", breaks = c(0, 0.2, 2.5, 20, 150))+
  scale_color_brewer(palette = "Dark2") +
  scale_fill_brewer(palette = "Dark2") +
  labs(
    y        = bquote(R[end]~~(mg/l)),
    x        = bquote(R[start]~~(mg/l)),
    title = "without 0.02N"
  ) +
  theme_bw(base_size = 12) +
  theme(legend.position = "bottom",
        strip.background = element_rect(fill = "grey95", color = "grey80")
  ))

ggsave(paste0(nu_folder, "figs/nu_fit3.png"))
ggsave(paste0(nu_folder, "figs/nu_fit3.pdf"))

fitfig+labs(title = "all data")+fitfig2+fitfig3+
  plot_layout(axes = "collect", guides = "collect")+
  plot_annotation(title = "Nutrient concentration decline on subsets of data", tag_levels = "A") &
  theme(legend.position = "bottom")
ggsave(paste0(nu_folder, "figs/fits_compare.png"))
ggsave(paste0(nu_folder, "figs/fits_compare.pdf"))





numed_c_est3_V <- numed_c%>%
  filter(ploidy != "start")%>%
  select(nutrient, ploidy, p_dw)%>%unique()%>%
  mutate(time = 1, lngrowth = 0, fw.begin = 1, fw.beginc = 0.05, R0 = 50)%>%
  add_epred_draws(nuc3_m, nlpar = "Vmax")
(nu_figV3 <- numed_c_est3_V%>%
    ggplot(aes(x = nutrient, y = .epred, color = ploidy, fill = ploidy))+
    geom_violin(quantiles = c(0.09, 0.5, 0.91), quantile.linetype = 1, quantile.linewidth = 1, 
                position = position_dodge(0.8), 
                alpha = 0.3)+
    #stat_halfeye(alpha = 0.5, .width = 0.82, size = 8)+
    labs(title = "without 0.02N",
         y = bquote(V[max]~~(mg/(g%*%d))),
         x = "")+
    scale_color_brewer(palette = "Dark2") +
    scale_fill_brewer(palette = "Dark2") +
    theme_bw(base_size = 12) +
    theme(legend.position = "bottom",
          strip.background = element_rect(fill = "grey95", color = "grey80")
    ))


numed_c_est3_Ks <- numed_c%>%
  filter(ploidy != "start")%>%
  select(ploidy, nutrient, p_dw)%>%unique()%>%
  mutate(time = 1, lngrowth = 0, fw.begin = 1, fw.beginc = 0.05, R0 = 50)%>%
  add_epred_draws(nuc3_m, nlpar = "Ks")
(nu_figKs3 <- numed_c_est3_Ks%>%
    ggplot(aes(x = nutrient, y = .epred, color = ploidy, fill = ploidy))+
    #stat_halfeye(alpha = 0.5, .width = 0.82, size = 8)+
    geom_violin(quantiles = c(0.09, 0.5, 0.91), quantile.linetype = 1, quantile.linewidth = 1, 
                position = position_dodge(width = 0.8), 
                alpha = 0.3)+
    labs(title = "without 0.02N",
         y = bquote(K[s]~~(mg/g)),
         x = "")+
    scale_color_brewer(palette = "Dark2") +
    scale_fill_brewer(palette = "Dark2") +
    theme_bw(base_size = 12) +
    theme(legend.position = "bottom",
          strip.background = element_rect(fill = "grey95", color = "grey80")
    ))

nu_figV3 + nu_figKs3+ 
  plot_layout(axes = "collect", guides = "collect")+
  plot_annotation(title = "estimated Monod nutrient uptake parameters", tag_levels = "A") &
  theme(legend.position = "bottom")
ggsave(paste0(nu_folder, "figs/Monod3.png"))
ggsave(paste0(nu_folder, "figs/Monod3.pdf"))



nu_figV + nu_figV2+nu_figV3+ 
  plot_layout(axes = "collect", guides = "collect")+
  plot_annotation(title = "estimated Vmax with alternative subsets of data", tag_levels = "A") &
  theme(legend.position = "bottom")
ggsave(paste0(nu_folder, "figs/Vmax_compare.png"))
ggsave(paste0(nu_folder, "figs/Vmax_compare.pdf"))

nu_figKs + nu_figKs2+ nu_figKs3+ 
  plot_layout(axes = "collect", guides = "collect")+
  plot_annotation(title = "estimated Ks with alternative subsets of data", tag_levels = "A") &
  theme(legend.position = "bottom")
ggsave(paste0(nu_folder, "figs/Ks_compare.png"))
ggsave(paste0(nu_folder, "figs/Ks_compare.pdf"))


#save Vmax and Ks posterior
VK_c_est3 <- numed_c_est3_V%>%
  rename(Vmax = .epred)%>%
  inner_join(numed_c_est3_Ks%>%
               rename(Ks = .epred))
save(VK_c_est3, file = paste0(nu_folder, "VK_posterior_estimation3.rda"))
