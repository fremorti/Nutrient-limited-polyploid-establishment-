library(tidyverse)
library(brms)
library(here)
library(tidybayes)
library(patchwork)

folder <- "./part 2 quota  population growth/"  #folder name within the project


# Read weight/population data-big pots, 
#fw in g
weight_ <- readr::read_csv(paste0(folder, "biomass.csv"))%>%
  rename(fw = fresh_w)%>%
  mutate(delta_t = delta_h/24,
         ploidy = factor(ploidy, labels = c("diploid", "tetraploid")))

# Create function that add starting fresh weight and medium per ploidy × geno × medium × replicate 
t0weight <- function(tib){
  t0 <- tib%>%filter(delta_h == 0)%>%
    mutate(starting_medium = medium_w-pot_lid_w)%>%
    select(id, fw, starting_medium)%>%
    rename(fw0 = fw)
  tib%>%left_join(t0, by = c("id")) %>%
    mutate(
      #fw concentration (g/l)
      fwc = fw/starting_medium*1000,
      gfw   = fw / fw0,
      lngfw = log(gfw))  
}
weight <- t0weight(weight_)


                             


# Read medium composition data
# (NO3 and PO4 in ppm or mg/l)
medium_ <- readr::read_csv(paste0(folder, "medium.csv"))
#convert to undilluted values: P medium 10x dilluted
medium <- medium_%>%
  mutate(NO3c = NO3*dilution_factor, PO4c = PO4*dilution_factor, 
         #convert mg/l of ion to mg/l of element
         N = NO3c*14/62, P = PO4c*31/95,
         cnonlim = ifelse(medium == "Ho-N", PO4c, ifelse(medium == "Ho-P", NO3c, NA)))
medium%>%filter(strain == "R_0")%>%
  pivot_longer(cols = c(NO3c, PO4c))%>%
  ggplot(aes(x = name, y = value, color = medium))+
  geom_point()

medium%>%filter(ploidy == "start")%>%
  pivot_longer(c("NO3c", "PO4c"), names_to = "nutrient", values_to = "R0")%>%
  group_by(medium, nutrient)%>%
  summarise(mean_R0 = mean(R0), sd_R0 = sd(R0))

# Read internal quota: duckweed composition data
# (NO3 and PO4 quota in mg/g dw biomass)

Q_weights <- readr::read_csv((paste0(folder, "plant_samples.csv")))%>%as_tibble()%>%
  select(id, fw, dw, p_dw, condition, nutrient_measured, ploidy)%>%
  rename(nutrient = nutrient_measured)
Q_ <- readr::read_csv(paste0(folder, "plant.csv"))%>%select(-C)%>%
  pivot_longer(cols = c(P, N), names_to = "nutrient", values_to = "qlim", names_prefix = "c")%>%
  mutate(ploidy = factor(ploidy, labels = c("diploid", "tetraploid")),
         delta_t = ifelse(timing == "end", 21, 0))
Q <- Q_%>%left_join(Q_weights)%>%
  filter(!is.na(qlim))
  

Q%>%ggplot(aes(x = condition, y = p_dw, color = ploidy))+
  geom_jitter(width = 0.1, height = 0)+
  facet_grid(~nutrient)


Q_start <- Q%>%filter(timing == "start")%>%
  mutate(logQ0 = log(qlim))

Q_end <- Q%>%filter(timing == "end")

# ---- Plots ----
# Dot plot with lines for fresh weight (fw)
(p_fw <- ggplot(
  weight,
  aes(
    x     = delta_t,
    y     = fw,
    color = ploidy,
    group = interaction(ploidy, medium, rep)
  )
) +
  geom_line(alpha = 0.6) +
  geom_point(size = 2, alpha = 0.9) +
  facet_wrap(~ medium, nrow = 1, scales = "free_y") +
  scale_color_brewer(palette = "Dark2") +
  labs(
    title    = "Growth fresh Weight Over Time by Replicate",
    x        = "Time since start (days)",
    y        = "Fresh weight (g)") +
  theme_bw(base_size = 12) +
  theme(
    legend.position = "bottom",
    strip.background = element_rect(fill = "grey95", color = "grey80")
  )
)
ggsave(filename = paste0(folder,"omission_growth.pdf"))
ggsave(filename = paste0(folder,"omission_growth.png"))


#log growth fw plot
(p_fw <- ggplot(
  weight,
  aes(
    x     = delta_t,
    y     = lngfw,
    color = ploidy,
    group = interaction(ploidy, medium, rep)
  )
) +
    geom_line(alpha = 0.6) +
    geom_point(size = 2, alpha = 0.9) +
    facet_wrap(~ medium, nrow = 1, scales = "free_y") +
    scale_color_brewer(palette = "Dark2") +
    labs(
      title    = "Log growth fresh Weight Over Time by Replicate",
      x        = "Time since start (days)",
      y        = "ln( fresh weight growth )") +
    theme_bw(base_size = 12) +
    theme(
      legend.position = "bottom",
      strip.background = element_rect(fill = "grey95", color = "grey80")
    )
)


#-----Q0 imputation-----
#estimate a mean and sd for each nutrient ploidy combination
fimp <- bf(logQ0 ~ 0+nutrient*ploidy,
           sigma ~ 0+nutrient*ploidy)
get_prior(fimp, data = Q_start)
pimp <- c(set_prior("normal(0, 1)", class = "b"),
          #set_prior("normal(2, 1)", coef = c("nutrientN", "nutrientP")),
          set_prior("normal(0, 1)", dpar = "sigma"))
mimp <- brm(formula = fimp,
            prior = pimp,
            data = Q_start,
            backend = "cmdstanr",
            cores = 4, chains = 4, iter = 4000)
save(mimp, file = paste0(folder, "fits/mimp"))
load(paste0(folder, "fits/mimp"))

mimp$fit

wq_imp_nd <- tibble(ploidy = c("diploid", "tetraploid"))%>%expand_grid(nutrient = c("N", "P"))
wq_imp_post_mean <- fitted(mimp, newdata = wq_imp_nd)%>%as_tibble()%>%select(Estimate)%>%
  rename(logQ0 = Estimate)%>%mutate(wq_imp_nd)
wq_imp_post_sd <- fitted(mimp, newdata = wq_imp_nd, dpar = "sigma")%>%as_tibble()%>%select(Estimate)%>%
  rename(logQ0_sd = Estimate)%>%mutate(wq_imp_nd)

#assemble dataset with biomass, imputed internal quota at start, and total quota (Q*N) at start and end
wq <- weight%>%select(id, ploidy, medium, rep, lngfw, starting_medium, day, delta_t, fw0)%>%
  mutate(nutrient = substr(medium, nchar(medium), nchar(medium)))%>%
  left_join(Q_end%>%mutate(day = max(weight$day))%>%
              select(id, ploidy, medium, day, qlim, nutrient), 
            by = c("id", "ploidy", "medium", "day", "nutrient"))%>%
  mutate(totQ_end = qlim*fw0*exp(lngfw))%>%
  pivot_longer(cols = c(totQ_end, lngfw), names_to = "metric")%>%
  filter(!is.na(value))%>%
  mutate(id = factor(id), set = "exp",
         isN = as.numeric(metric == "lngfw"))%>%
  left_join(wq_imp_post_mean, by = c("ploidy", "nutrient"))%>%
  left_join(wq_imp_post_sd, by = c("ploidy", "nutrient"))%>%
  mutate(#add observer effect (Z = me, T = Thibault)
         obs = ifelse(day == 5, "Z", "T"))


#-----coupled biomass and total nutrients-----
fcoup_imp1 <- bf(value ~ isN*(-
                               m*delta_t-
                               log(B + (1-B)*exp(-r*delta_t))+o)+
                  (1-isN)*(totQ0*exp(-m*delta_t)),
                nlf(B ~ exp(logqmin)/exp(logq0)),
                nlf(totQ0 ~ exp(logq0)*fw0), 
                logq0 ~ 0 + me(logQ0, logQ0_sd, gr = id),
                logqmin ~ nutrient*ploidy, 
                nlf(r ~ exp(logr)),
                logr ~ nutrient*ploidy + (1|A|id), 
                nlf(m ~ exp(logm)),
                logm ~ nutrient*ploidy + (1|A|id),
                o ~ 0 + (1|obs),
                sigma ~ 0+metric,
                nl = T)


get_prior(fcoup_imp1, data = wq)

pcoup_imp1<- c(set_prior("normal(0, 1)", nlpar = c("logqmin", "logr")),
              set_prior("normal(0, 1)", nlpar = "logm"),
              set_prior("cauchy(0, 1)", nlpar = "o", class = "sd"),
              set_prior("cauchy(0, 0.2)", nlpar = c("logm", "logr"), class = "sd"),
              set_prior("lkj(2)", class = "cor"),
              set_prior("constant(1)", nlpar = "logq0"),
              set_prior("cauchy(0, 1)", dpar = "sigma")
)
m_coup_imp1<- brm(data = wq,
                  prior = pcoup_imp1,
                  formula = fcoup_imp1,
                  save_pars = save_pars(latent = TRUE),
                  backend = "cmdstanr", silent = 0, cores = 4, chains = 4, iter = 4000)


pp_check(m_coup_imp1, resp = "value")
m_coup_imp1$fit
#plot(m_coup_imp1)

save(m_coup_imp1, file = paste0(folder, "fits/m_coup_imp1"))
load(paste0(folder, "fits/m_coup_imp1"))


nd_coup_imp1 <- wq%>%select(nutrient, ploidy, logQ0, logQ0_sd)%>%unique()%>%
  mutate(id = 1:4, bs = "T", isN = 1, metric = "lngfw", fw0 = 1)%>%
  expand_grid(delta_t = 0:23)
nd_coup_imp1_id <- wq%>%select(nutrient, ploidy, id, logQ0, logQ0_sd, fw0)%>%unique()%>%
  mutate(id = factor(id), obs = "T", isN = 1, metric = "lngfw")%>%
  expand_grid(delta_t = 0:23)
m_coup_imp1_post <- fitted(m_coup_imp1, re_formula = NA, newdata = nd_coup_imp1, resp = "value")%>%as_tibble()%>%
  mutate(across(c(1, 3, 4), exp), nd_coup_imp1,
         nutrient = factor(nutrient, labels = c("NO3 omission", "PO4 omission")),
         ploidy = factor(ploidy, labels = c("diploid", "tetraploid")))
m_coup_imp1_post%>%
  ggplot(aes(x = delta_t, color = ploidy, y = Estimate))+
  geom_line()+
  geom_ribbon(aes(ymin = Q2.5, ymax = Q97.5, fill = ploidy), color = NA, alpha = 0.2)+
  geom_point(data = wq%>%filter(metric == "lngfw")%>%
               mutate(nutrient = factor(nutrient, labels = c("NO3 omission", "PO4 omission")),
                                      ploidy = factor(ploidy, labels = c("diploid", "tetraploid"))), 
             aes(y = exp(value)))+
  facet_grid(~ nutrient, scale = "free_y") +
  scale_color_brewer(palette = "Dark2") +
  scale_fill_brewer(palette = "Dark2") +
  labs(
    title    = "biomass growth in nutrient omission",
    y        = bquote(N/N[0]),
    x = "time (days)"
  ) +
  theme_bw(base_size = 12) +
  theme(
    legend.position = "bottom",
    strip.background = element_rect(fill = "grey95", color = "grey80")
  )
ggsave(paste0(folder, "figs/fig3.png"))
ggsave(paste0(folder, "figs/fig3.pdf"))

m_coup_imp1_post_id <- fitted(m_coup_imp1, newdata = nd_coup_imp1_id, resp = "value")%>%as_tibble()%>%
  mutate(nd_coup_imp1_id, across(c(1, 3, 4), exp),
         nutrient = factor(nutrient, labels = c("NO3 omission", "PO4 omission")),
         ploidy = factor(ploidy, labels = c("diploid", "tetraploid")))
m_coup_imp1_post_id%>%ggplot(aes(x = delta_t, color = ploidy, y = Estimate, group = id))+
  geom_line()+
  #geom_ribbon(aes(ymin = Q2.5, ymax = Q97.5, fill = ploidy), color = NA, alpha = 0.2)+
  geom_point(data = wq%>%filter(metric == "lngfw")%>%
               mutate(nutrient = factor(nutrient, labels = c("NO3 omission", "PO4 omission")),
                      ploidy = factor(ploidy, labels = c("diploid", "tetraploid"))), 
             aes(y = exp(value)))+
  facet_grid(~ nutrient, scale = "free_y") +
  scale_color_brewer(palette = "Dark2") +
  scale_fill_brewer(palette = "Dark2") +
  labs(
    title    = "coupled nutrient uptake model",
    y        = bquote(N/N[0]),
    x        = "time (days)"
  ) +
  theme_bw(base_size = 12) +
  theme(
    legend.position = "bottom",
    strip.background = element_rect(fill = "grey95", color = "grey80")
  )
ggsave(paste0(folder, "figs/fit_id.png"))
ggsave(paste0(folder, "figs/fit_id.pdf"))


nd_coup_imp1_p <- wq%>%select(nutrient, ploidy)%>%unique()%>%
  arrange(nutrient)%>%
  mutate(obs = "T", isN = 1, metric = "lngfw", id = 1, delta_t = 0, fw0 = 1, logQ0 = 0, logQ0_sd = 0.1)

m_coup_imp1_post_r <- nd_coup_imp1_p%>%
  add_epred_draws(m_coup_imp1, re_formula = NA, resp = "value", nlpar = "r")
(figimp1_r <- m_coup_imp1_post_r%>%ggplot(aes(x = nutrient, color = ploidy, fill = ploidy, y = .epred))+
    geom_violin(quantiles = c(0.09, 0.5, 0.91), quantile.linetype = 1, quantile.linewidth = 1, position = position_dodge(width = 0.25), alpha = 0.3)+
    #stat_halfeye(alpha = 0.5, .width = 0.82)+
    labs(
      #title    = "estimated intrinsic growth rate",
      y        = bquote(r[max]~~(day^-1)),
      x = ""
    ) +
    scale_color_brewer(palette = "Dark2") +
    scale_fill_brewer(palette = "Dark2") +
    theme_bw(base_size = 12) +
    theme(
      legend.position = "none",
      strip.background = element_rect(fill = "grey95", color = "grey80")
    ))

m_coup_imp1_post_logqmin <- nd_coup_imp1_p%>%
  add_epred_draws(m_coup_imp1, re_formula = NA, resp = "value", nlpar = "logqmin")
(figimp1_qmin <- m_coup_imp1_post_logqmin%>%
    ggplot(aes(x = nutrient, color = ploidy, fill = ploidy, y = exp(.epred)))+
    geom_violin(quantiles = c(0.09, 0.5, 0.91), quantile.linetype = 1, quantile.linewidth = 1, position = position_dodge(width = 0.25), alpha = 0.3)+
    #stat_halfeye(alpha = 0.5, .width = 0.82)+
    scale_color_brewer(palette = "Dark2") +
    scale_fill_brewer(palette = "Dark2") +
    labs(
      #title    = "estimated minimal quota",
      y        = bquote(q[min]~~(mg/g)),
      x        = ""
    ) +
    theme_bw(base_size = 12) +
    theme(
      legend.position = "none",
      strip.background = element_rect(fill = "grey95", color = "grey80")
    ))

m_coup_imp1_post_m <- nd_coup_imp1_p%>%
  add_epred_draws(m_coup_imp1, re_formula = NA, resp = "value", nlpar = "m")
(figimp1_m <- m_coup_imp1_post_m%>%
    ggplot(aes(x = nutrient, color = ploidy, fill = ploidy, y = .epred))+
    geom_violin(quantiles = c(0.09, 0.5, 0.91), quantile.linetype = 1, quantile.linewidth = 1, position = position_dodge(width = 0.25), alpha = 0.3)+
    #stat_halfeye(alpha = 0.5, .width = 0.82)+
    scale_color_brewer(palette = "Dark2") +
    scale_fill_brewer(palette = "Dark2") +
    labs(
      #title    = "estimated mortality",
      y        = bquote(m~~(day^-1)),
      x = ""
    ) +
    theme_bw(base_size = 12) +
    theme(
      legend.position = "none",
      strip.background = element_rect(fill = "grey95", color = "grey80")
    ))

post_coup_imp1_p <- m_coup_imp1_post_logqmin%>%rename(logqmin = .epred)%>%ungroup()%>%
  mutate(r = m_coup_imp1_post_r$.epred, m = m_coup_imp1_post_m$.epred)
save(post_coup_imp1_p, file = paste0(folder, "rqminm_posterior_estimation.rda"))
(fig_corr_rqmin <- post_coup_imp1_p%>%
  slice_sample(n = 10000)%>%
  ggplot(aes(x = r, y = logqmin, color = ploidy))+
  geom_point(alpha = 0.05)+
  guides(colour = guide_legend(override.aes = list(alpha = 1)))+
  facet_wrap("nutrient"))
(fig_corr_rm <- post_coup_imp1_p%>%
  slice_sample(n = 10000)%>%
  ggplot(aes(x = r, y = m, color = ploidy))+
  guides(colour = guide_legend(override.aes = list(alpha = 1)))+
  geom_point(alpha = 0.05)+
  facet_wrap("nutrient"))
(fig_corr_mqmin <- post_coup_imp1_p%>%
  slice_sample(n = 10000)%>%
  ggplot(aes(x = m, y = logqmin, color = ploidy))+
  geom_point(alpha = 0.05)+
  guides(colour = guide_legend(override.aes = list(alpha = 1)))+
  facet_wrap("nutrient"))
fig_corr_rqmin+fig_corr_rm+fig_corr_mqmin+guide_area()+ 
  plot_layout(guides = "collect")+
  plot_annotation(title = "Correlation between Droop growth parameters", tag_levels = "A") &
  theme(panel.spacing.x = unit(0.08, "npc"))
ggsave(paste0(folder, "figs/rmqmincorrelation.png"))
ggsave(paste0(folder, "figs/rmqmincorrelation.pdf"))

nd_coup_imp1_p_id <- wq%>%select(nutrient, ploidy, id, logQ0_sd, fw0)%>%unique()%>%
  left_join(gather_draws(m_coup_imp1,`Xme_melogQ0`[id] , regex = T)%>%
              group_by(id)%>%summarize(logQ0 = mean(.value))%>%
              mutate(id = factor(id), obs = "T", isN = 1, metric = "lngfw", delta_t = 1), 
            by = "id")

m_coup_imp1_post_logr_id <- add_epred_draws(m_coup_imp1, newdata = nd_coup_imp1_p_id, resp = "value", nlpar = "logr")
m_coup_imp1_post_logqmin_id <- add_epred_draws(m_coup_imp1, newdata = nd_coup_imp1_p_id, resp = "value", nlpar = "logqmin")
m_coup_imp1_post_logm_id <- add_epred_draws(m_coup_imp1, newdata = nd_coup_imp1_p_id, resp = "value", nlpar = "logm")
post_coup_imp1_p_id <- m_coup_imp1_post_logqmin_id%>%rename(logqmin = .epred)%>%ungroup()%>%
  mutate(logr = m_coup_imp1_post_logr_id$.epred, logm = m_coup_imp1_post_logm_id$.epred)

post_Q_imp1 <- post_coup_imp1_p_id%>%expand_grid(t = 0:21)%>%
  mutate(Q = exp(logqmin) + (exp(logQ0) - exp(logqmin))*exp(-exp(logr)*t))%>%
  group_by(nutrient, ploidy, id, t)%>%
  summarise(Q_mean = mean(Q), Q09 = quantile(Q, probs = 0.09), Q91 = quantile(Q, probs = 0.91))%>%
  ungroup()%>%
  mutate(ploidy = factor(ploidy, labels = c("diploid", "tetraploid")))

(figimp1_Q <- post_Q_imp1%>%
    ggplot(aes(x = t, color = ploidy, y = Q_mean, group = id))+
    geom_line()+
    geom_ribbon(aes(ymin = Q09, ymax = Q91, fill = ploidy), color = NA, alpha = 0.1)+
    geom_point(data = Q%>%filter(timing == "start" | substr(medium, nchar(medium), nchar(medium)) == nutrient), 
               aes(y = qlim, x = delta_t))+
    scale_color_brewer(palette = "Dark2") +
    scale_fill_brewer(palette = "Dark2") +
    facet_grid(~nutrient)+
    labs(
      #title    = "measured and forecasted internal quota change",
      y        = bquote(Q~~(mg/g)),
      x        = "time (days)"
    ) +
    theme_bw(base_size = 12) +
    theme(
      legend.position = "bottom",
      strip.background = element_rect(fill = "grey95", color = "grey80")
    ))

post_Q_imp1%>%filter(nutrient == "P")%>%
  ggplot(aes(x = t, color = ploidy, y = Q_mean, group = id))+
  geom_line()+
  #geom_line(aes(y = 1/gNmean), linetype = 2)+
  geom_point(data = Q%>%filter(nutrient == "P", is.na(medium)|medium == "Ho-P"), 
             aes(y = qlim, x = delta_t))+
  scale_color_brewer(palette = "Dark2") +
  scale_fill_brewer(palette = "Dark2") +
  labs(
    title    = "measured and forecasted internal quota change",
    y        = "Q (mg/g)"
  ) +
  theme_bw(base_size = 12) +
  theme(
    legend.position = "bottom",
    strip.background = element_rect(fill = "grey95", color = "grey80")
  )
(figimp1_r+figimp1_qmin+figimp1_m+free(figimp1_Q))+ 
  plot_layout(axes = "collect")+
  plot_annotation(title = "Estimated Droop growth parameters and quota decline", tag_levels = "A") &
  theme()
ggsave(paste0(folder, "figs/fig4_Droop.png"))
ggsave(paste0(folder, "figs/fig4_Droop.pdf"))


#------total nutrients but with only ploidy effects on intrinsic growth-----
fcoup_imp2 <- bf(value ~ isN*(-
                                m*delta_t-
                                log(B + (1-B)*exp(-r*delta_t))+o)+
                   (1-isN)*(totQ0*exp(-m*delta_t)), 
                 nlf(B ~ exp(logqmin)/exp(logq0)),
                 nlf(totQ0 ~ exp(logq0)*fw0), 
                 logq0 ~ 0 + me(logQ0, logQ0_sd, gr = id),
                 logqmin ~ nutrient*ploidy, 
                 nlf(r ~ exp(logr)),
                 logr ~ ploidy, 
                 nlf(m ~ exp(logm)),
                 logm ~ nutrient*ploidy + (1|A|id),
                 o ~ 0 + (1|obs),
                 sigma ~ 0+metric,
                 nl = T)

get_prior(fcoup_imp2, data = wq)

pcoup_imp2<- c(set_prior("normal(0, 1)", nlpar = c("logqmin", "logr")),
               set_prior("normal(0, 1)", nlpar = "logm"),
               set_prior("cauchy(0, 1)", nlpar = "o", class = "sd"),
               set_prior("cauchy(0, 1)", nlpar = c("logm"), class = "sd"),
               #set_prior("lkj(2)", class = "cor"),
               set_prior("constant(1)", nlpar = "logq0"),
               set_prior("normal(0, 1)", dpar = "sigma")
)
m_coup_imp2<- brm(data = wq,
                  prior = pcoup_imp2,
                  formula = fcoup_imp2,
                  save_pars = save_pars(latent = TRUE),
                  backend = "cmdstanr", silent = 0, cores = 4, chains = 4, iter = 4000)


pp_check(m_coup_imp2, resp = "value")
m_coup_imp2$fit
#plot(m_coup_imp2)

save(m_coup_imp2, file = paste0(folder, "fits/m_coup_imp2"))
load(paste0(folder, "fits/m_coup_imp2"))


nd_coup_imp2 <- wq%>%select(nutrient, ploidy, logQ0, logQ0_sd)%>%unique()%>%
  mutate(id = 1:4, bs = "T", isN = 1, metric = "lngfw", fw0 = 1)%>%
  expand_grid(delta_t = 0:23)
nd_coup_imp2_id <- wq%>%select(nutrient, ploidy, id, logQ0, logQ0_sd, fw0)%>%unique()%>%
  mutate(id = factor(id), obs = "T", isN = 1, metric = "lngfw")%>%
  expand_grid(delta_t = 0:23)
m_coup_imp2_post <- fitted(m_coup_imp2, re_formula = NA, newdata = nd_coup_imp2, resp = "value")%>%as_tibble()%>%
  mutate(across(c(1, 3, 4), exp), nd_coup_imp2,
         nutrient = factor(nutrient, labels = c("NO3 omission", "PO4 omission")),
         ploidy = factor(ploidy, labels = c("diploid", "tetraploid")))
m_coup_imp2_post%>%
  ggplot(aes(x = delta_t, color = ploidy, y = Estimate))+
  geom_line()+
  geom_ribbon(aes(ymin = Q2.5, ymax = Q97.5, fill = ploidy), color = NA, alpha = 0.2)+
  geom_point(data = wq%>%filter(metric == "lngfw")%>%
               mutate(nutrient = factor(nutrient, labels = c("NO3 omission", "PO4 omission")),
                                      ploidy = factor(ploidy, labels = c("diploid", "tetraploid"))), 
             aes(y = exp(value)))+
  facet_grid(~ nutrient, scale = "free_y") +
  scale_color_brewer(palette = "Dark2") +
  scale_fill_brewer(palette = "Dark2") +
  labs(
    title    = "biomass growth in nutrient omission",
    y        = bquote(N/N[0]),
    x = "time (days)"
  ) +
  theme_bw(base_size = 12) +
  theme(
    legend.position = "bottom",
    strip.background = element_rect(fill = "grey95", color = "grey80")
  )
ggsave(paste0(folder, "figs/fit_alt.png"))
ggsave(paste0(folder, "figs/fit_alt.pdf"))

m_coup_imp2_post_id <- fitted(m_coup_imp2, newdata = nd_coup_imp2_id, resp = "value")%>%as_tibble()%>%
  mutate(nd_coup_imp2_id, across(c(1, 3, 4), exp),
         nutrient = factor(nutrient, labels = c("NO3 omission", "PO4 omission")),
         ploidy = factor(ploidy, labels = c("diploid", "tetraploid")))
m_coup_imp2_post_id%>%ggplot(aes(x = delta_t, color = ploidy, y = Estimate, group = id))+
  geom_line()+
  #geom_ribbon(aes(ymin = Q2.5, ymax = Q97.5, fill = ploidy), color = NA, alpha = 0.2)+
  geom_point(data = wq%>%filter(metric == "lngfw")%>%
               mutate(nutrient = factor(nutrient, labels = c("NO3 omission", "PO4 omission")),
                      ploidy = factor(ploidy, labels = c("diploid", "tetraploid"))), 
             aes(y = exp(value)))+
  facet_grid(~ nutrient, scale = "free_y") +
  scale_color_brewer(palette = "Dark2") +
  scale_fill_brewer(palette = "Dark2") +
  labs(
    title    = "coupled nutrient uptake model",
    y        = bquote(N/N[0]),
    x        = "time (days)"
  ) +
  theme_bw(base_size = 12) +
  theme(
    legend.position = "bottom",
    strip.background = element_rect(fill = "grey95", color = "grey80")
  )
ggsave(paste0(folder, "figs/fit_id_Q_alt.png"))
ggsave(paste0(folder, "figs/fit_id_Q_alt.pdf"))


nd_coup_imp2_p <- wq%>%select(nutrient, ploidy)%>%unique()%>%
  arrange(nutrient)%>%
  mutate(obs = "T", isN = 1, metric = "lngfw", id = 1, delta_t = 0, totQ_0 = 1, logQ0 = 0, logQ0_sd = 0.1, fw0 = 1)

m_coup_imp2_post_logr <- nd_coup_imp2_p%>%
  add_epred_draws(m_coup_imp2, re_formula = NA, resp = "value", nlpar = "r")%>%
  ungroup()%>%
  mutate(ploidy = factor(ploidy, labels = c("diploid", "tetraploid")))
(figimp2_r <- m_coup_imp2_post_logr%>%ggplot(aes(x = ploidy, color = ploidy, y = .epred))+
    geom_violin(quantiles = c(0.09, 0.5, 0.91), quantile.linetype = 2)+
    facet_grid(~ nutrient) +
    scale_color_brewer(palette = "Dark2") +
    labs(
      #title    = "estimated intrinsic growth rate",
      y        = bquote(r[max]~~(day^-1)),
      x = ""
    ) +
    theme_bw(base_size = 12) +
    theme(
      legend.position = "none",
      strip.background = element_rect(fill = "grey95", color = "grey80"),
      axis.text.x = element_blank(), axis.ticks.x = element_blank()
    ))

m_coup_imp2_post_logqmin <- nd_coup_imp2_p%>%
  add_epred_draws(m_coup_imp2, re_formula = NA, resp = "value", nlpar = "logqmin")%>%
  ungroup()
(figimp2_qmin <- m_coup_imp2_post_logqmin%>%
    ggplot(aes(x = ploidy, color = ploidy, y = exp(.epred)))+
    geom_violin(quantiles = c(0.09, 0.5, 0.91), quantile.linetype = 2)+
    facet_grid(~ nutrient) +
    scale_color_brewer(palette = "Dark2") +
    labs(
      #title    = "estimated minimal quota",
      y        = bquote(q[min]~~(mg/g)),
      x        = ""
    ) +
    theme_bw(base_size = 12) +
    theme(
      legend.position = "none",
      strip.background = element_rect(fill = "grey95", color = "grey80"),
      axis.text.x = element_blank(), axis.ticks.x = element_blank()
    ))

m_coup_imp2_post_logm <- nd_coup_imp2_p%>%add_epred_draws(m_coup_imp2, re_formula = NA, resp = "value", nlpar = "m")%>%
  ungroup()%>%
  mutate(ploidy = factor(ploidy, labels = c("diploid", "tetraploid")))
(figimp2_m <- m_coup_imp2_post_logm%>%ggplot(aes(x = ploidy, color = ploidy, y = .epred))+
    geom_violin(quantiles = c(0.09, 0.5, 0.91), quantile.linetype = 2)+
    facet_grid(~ nutrient) +
    scale_color_brewer(palette = "Dark2") +
    labs(
      #title    = "estimated mortality",
      y        = bquote(m~~(day^-1)),
      x = ""
    ) +
    theme_bw(base_size = 12) +
    theme(
      legend.position = "none",
      strip.background = element_rect(fill = "grey95", color = "grey80"),
      axis.text.x = element_blank(), axis.ticks.x = element_blank()
    ))

post_coup_imp2_p <- m_coup_imp2_post_logqmin%>%rename(logqmin = .epred)%>%ungroup()%>%
  mutate(r = m_coup_imp1_post_r$.epred, m = m_coup_imp1_post_m$.epred)
save(post_coup_imp2_p, file = paste0(folder, "rqminm_posterior_estimation_2.rda"))

post_coup_imp2_p%>%
  slice_sample(n = 10000)%>%
  ggplot(aes(x = r, y = logqmin, color = ploidy))+
  geom_point(alpha = 0.05)+
  facet_wrap("nutrient")
post_coup_imp2_p%>%
  slice_sample(n = 10000)%>%
  ggplot(aes(x = r, y = m, color = ploidy))+
  geom_point(alpha = 0.05)+
  facet_wrap("nutrient")
post_coup_imp2_p%>%
  slice_sample(n = 10000)%>%
  ggplot(aes(x = m, y = logqmin, color = ploidy))+
  geom_point(alpha = 0.05)+
  facet_wrap("nutrient")

nd_coup_imp2_p_id <- wq%>%select(nutrient, ploidy, id, logQ0_sd, fw0)%>%unique()%>%
  left_join(gather_draws(m_coup_imp2,`Xme_melogQ0`[id] , regex = T)%>%
              group_by(id)%>%summarize(logQ0 = mean(.value))%>%
              mutate(id = factor(id), obs = "T", isN = 1, metric = "lngfw", delta_t = 1), 
            by = "id")

m_coup_imp2_post_logr_id <- add_epred_draws(m_coup_imp2, newdata = nd_coup_imp2_p_id, resp = "value", nlpar = "logr")
m_coup_imp2_post_logqmin_id <- add_epred_draws(m_coup_imp2, newdata = nd_coup_imp2_p_id, resp = "value", nlpar = "logqmin")
m_coup_imp2_post_logm_id <- add_epred_draws(m_coup_imp2, newdata = nd_coup_imp2_p_id, resp = "value", nlpar = "logm")
post_coup_imp2_p_id <- m_coup_imp2_post_logqmin_id%>%rename(logqmin = .epred)%>%ungroup()%>%
  mutate(logr = m_coup_imp2_post_logr_id$.epred, logm = m_coup_imp2_post_logm_id$.epred)

post_Q_imp2 <- post_coup_imp2_p_id%>%expand_grid(t = 0:21)%>%
  mutate(Q = exp(logqmin) + (exp(logQ0) - exp(logqmin))*exp(-exp(logr)*t))%>%
  group_by(nutrient, ploidy, id, t)%>%
  summarise(Q_mean = mean(Q), Q09 = quantile(Q, probs = 0.09), Q91 = quantile(Q, probs = 0.91))%>%
  ungroup()%>%
  mutate(ploidy = factor(ploidy, labels = c("diploid", "tetraploid")))

(figimp2_Q <- post_Q_imp2%>%
    ggplot(aes(x = t, color = ploidy, y = Q_mean, group = id))+
    geom_line()+
    geom_ribbon(aes(ymin = Q09, ymax = Q91, fill = ploidy), color = NA, alpha = 0.1)+
    geom_point(data = Q%>%filter(timing == "start" | substr(medium, nchar(medium), nchar(medium)) == nutrient), 
               aes(y = qlim, x = delta_t))+
    scale_color_brewer(palette = "Dark2") +
    scale_fill_brewer(palette = "Dark2") +
    facet_grid(~nutrient)+
    labs(
      #title    = "measured and forecasted internal quota change",
      y        = bquote(Q (mg/g)),
      x        = "time (days)"
    ) +
    theme_bw(base_size = 12) +
    theme(
      legend.position = "bottom",
      strip.background = element_rect(fill = "grey95", color = "grey80")
    ))

post_Q_imp2%>%filter(nutrient == "P")%>%
  ggplot(aes(x = t, color = ploidy, y = Q_mean, group = id))+
  geom_line()+
  #geom_line(aes(y = 1/gNmean), linetype = 2)+
  geom_point(data = Q%>%filter(nutrient == "P", is.na(medium)|medium == "Ho-P"), 
             aes(y = qlim, x = delta_t))+
  scale_color_brewer(palette = "Dark2") +
  scale_fill_brewer(palette = "Dark2") +
  labs(
    title    = "measured and forecasted internal quota change",
    y        = "Q (mg/g)"
  ) +
  theme_bw(base_size = 12) +
  theme(
    legend.position = "bottom",
    strip.background = element_rect(fill = "grey95", color = "grey80")
  )

(figimp2_r+figimp2_qmin+figimp2_m+free(figimp2_Q))+ 
  plot_layout(axes = "collect")+
  plot_annotation(title = "Estimated Droop growth parameters and quota decline", tag_levels = "A") &
  theme()
ggsave(paste0(folder, "figs/Droop_alt.png"))
ggsave(paste0(folder, "figs/Droop_alt.pdf"))
