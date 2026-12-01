library(tidyverse)
library(tidybayes)

folder <- "./part 2 quota  population growth/"  #folder name within the project
nu_folder <- "./part 3 nutrient uptake rates/"

load(paste0(folder, "rqminm_posterior_estimation.rda"))
load(paste0(nu_folder, "VK_posterior_estimation.rda"))

#combine all droop monod parameters
DM_posterior <- inner_join(VK_c_est%>%
                             ungroup()%>%
                             mutate(mnutrient_fraction = ifelse(nutrient == "NO3", 14/62, ifelse(nutrient == "PO4", 30.974/94.97, NA)),
                                    across(c("Vmax", "Ks"), ~.*mnutrient_fraction),
                                    nutrient = c("NO3" = "N", "PO4"= "P")[.$nutrient]), 
                          post_coup_imp1_p,
                          by = c("nutrient", "ploidy", ".draw"))%>%
  mutate(qmin = exp(logqmin),
         R_star = Ks * r * qmin * m / (Vmax * (r-m) - r * qmin *m),
         m_uptake = Vmax * R_star/(R_star + Ks))
DM_posterior_w <- DM_posterior%>%
  pivot_wider(names_from = nutrient, values_from = c(R_star, m_uptake, Ks, Vmax), id_cols = c(ploidy, .draw))

DM_posterior_s <- DM_posterior_w%>%
  group_by(ploidy)%>%
  summarise(across(.cols = 2:5, .fns = c(median = median, Q_0.04 = ~quantile(., prob = 0.04), Q_0.96 = ~quantile(., prob = 0.96)), .names = "{.col}_{.fn}"))


DM_posterior_s%>%ggplot(aes(x = R_star_N_median,  y = R_star_P_median, color = ploidy))+
  geom_point(size = 4)+
  geom_errorbar(aes(ymin = R_star_P_Q_0.04, ymax = R_star_P_Q_0.96), width = 0.00005)+
  geom_errorbar(aes(xmin = R_star_N_Q_0.04, xmax = R_star_N_Q_0.96), width = 0.000001)+
  geom_segment(aes(xend = 0.002, yend = R_star_P_median))+
  geom_segment(aes(xend = R_star_N_median, yend = 2e-5))+
  geom_abline(aes(slope = m_uptake_P_median/m_uptake_N_median, intercept = R_star_P_median-R_star_N_median*m_uptake_P_median/m_uptake_N_median, color = ploidy), linetype = 2)+
  #geom_segment(aes(xend = pmin(0.002, R_star_N_median + (2e-5-R_star_P_median)/m_uptake_P_median*m_uptake_N_median),
  #                yend = pmin(2e-05, R_star_P_median + (0.002-R_star_N_median)*m_uptake_P_median/m_uptake_N_median)),
  #           linetype = 2)+
  labs(title = "competition for limited essential nutrients", x = bquote("Nitrogen concentration "(mg/l)), y = bquote("Phosphorous concentration "(mg/l)))+
  lims(x = c(0, NA), y = c(0, NA))+
  scale_color_brewer(palette = "Dark2") +
  scale_fill_brewer(palette = "Dark2") +
  theme_bw(base_size = 12) +
  theme(
    legend.position = "bottom",
    strip.background = element_rect(fill = "grey95", color = "grey80")
  )
ggsave("figs/synthesis_median.png")
ggsave("figs/synthesis_median.pdf")


DM_posterior_w%>%
  group_by(ploidy)%>%
  slice_sample(n = 500)%>%
  mutate(across(2:5, .fns = c(median = median), .names = "{.col}_{.fn}"))%>%
  ggplot(aes(x = R_star_N,  y = R_star_P, color = ploidy))+
  geom_point(alpha = 0.02)+
  #stat_pointinterval(aes(y = R_star_P), .width = c(0.66, 0.92, 0.99))+
  #stat_pointinterval(aes(x = R_star_N), .width = c(0.66, 0.92, 0.99))+
  #geom_segment(aes(xend = 0.1, yend = R_star_P_median))+
  #geom_segment(aes(xend = R_star_N_median, yend = 1e-3))+
  #geom_segment(aes(xend = pmin(0.1, R_star_N_median + (1e-3-R_star_P_median)/m_uptake_P_median*m_uptake_N_median),
  #               yend = pmin(1e-03, R_star_P_median + (0.1-R_star_N_median)*m_uptake_P_median/m_uptake_N_median)),
  #                linetype = 2)+
  geom_segment(aes(xend = pmin(0.1, R_star_N + (1e-3-R_star_P)/m_uptake_P*m_uptake_N),
                 yend = pmin(1e-03, R_star_P + (0.1-R_star_N)*m_uptake_P/m_uptake_N)),
                alpha = 0.01)+
  labs(title = "competition for limited essential nutrients", x = "Nitrogen supply (mg/l/d)", y = "Phosphorous supply (mg/l/d)")+
  theme_bw(base_size = 12) +
  theme(
    legend.position = "bottom",
    strip.background = element_rect(fill = "grey95", color = "grey80")
  )

DM_posterior_coex <- DM_posterior_w%>%
  mutate(across(3:4, ~ifelse(ploidy == "diploid", -1*., .), .names = "{.col}_"))%>%
  group_by(.draw)%>%
  summarise(across(c("R_star_N_", "R_star_P_"), sum, .names = "{.col}d"))%>%
  right_join(DM_posterior_w)%>%
  filter((R_star_N_d>0) == (R_star_P_d<0))%>%
  group_by(ploidy)%>%
  mutate(across(4:7, .fns = c(median = median), .names = "{.col}_{.fn}"))


DM_posterior_coex_ <- DM_posterior_coex%>%
  group_by(.draw)%>%
  mutate(R_star_N_max = max(R_star_N), R_star_P_max = max(R_star_P),
         m_uptake_N_coex = Vmax_N*R_star_N_max/(R_star_N_max+Ks_N), 
         m_uptake_P_coex = Vmax_P*R_star_P_max/(R_star_P_max+Ks_P),
         slope_coex = m_uptake_P_coex/m_uptake_N_coex)
DM_posterior_coex_%>%
  group_by(R_star_N_d<0)%>%
  summarize(count = n())


DM_posterior_coex_2 <- DM_posterior_coex_%>%
  summarize(g = sum(ifelse(ploidy == "diploid", -1*slope_coex, slope_coex)))%>%
  right_join(DM_posterior_coex_)%>%
  mutate(self_limiting = g*R_star_P_d > 0)%>%
  filter(self_limiting)
  
DM_posterior_coex_samp <- DM_posterior_coex_2%>%
  ungroup()%>%
  select(.draw)%>%unique()%>%
  slice_sample(n = 4)%>%
  left_join(DM_posterior_coex_2)



DM_posterior_coex_samp%>%
  group_by(.draw)%>%
  right_join(DM_posterior_coex_samp)%>%
  ggplot(aes(x = R_star_N,  y = R_star_P, color = ploidy))+
  #stat_pointinterval(aes(y = R_star_P), .width = c(0.66, 0.92, 0.99))+
  #stat_pointinterval(aes(x = R_star_N), .width = c(0.66, 0.92, 0.99))+
  geom_segment(aes(xend = 0.002, yend = R_star_P), alpha = 0.5)+
  geom_segment(aes(xend = R_star_N, yend = 3e-5), alpha = 0.5)+
  geom_point()+
  #geom_segment(aes(xend = pmin(0.1, R_star_N_median + (1e-3-R_star_P_median)/m_uptake_P_median*m_uptake_N_median),
  #               yend = pmin(1e-03, R_star_P_median + (0.1-R_star_N_median)*m_uptake_P_median/m_uptake_N_median)),
  #                linetype = 2)+
  #geom_segment(aes(xend = pmin(0.1, R_star_N + (1e-3-R_star_P)/m_uptake_P*m_uptake_N),
  #                 yend = pmin(1e-03, R_star_P + (0.1-R_star_N)*m_uptake_P/m_uptake_N)),
  #             alpha = 1)+
  geom_segment(aes(x = R_star_N_max,
                   y = R_star_P_max,
                   xend = pmin(0.002, R_star_N_max + (2e-5-R_star_P_max)/m_uptake_P_coex*m_uptake_N_coex),
                   yend = pmin(2e-05, R_star_P_max + (0.002-R_star_N_max)*m_uptake_P_coex/m_uptake_N_coex)),
               alpha = 0.5, linetype = 2)+
  geom_point(aes(x = R_star_N_max, R_star_P_max), color = "black")+
  labs(title = "posterior samples that fullfil coexistence requirements", x = "Nitrogen supply (mg/l/d)", y = "Phosphorous supply (mg/l/d)")+
  scale_color_brewer(palette = "Dark2") +
  scale_fill_brewer(palette = "Dark2") +
  theme_bw(base_size = 12) +
  theme(
    legend.position = "bottom",
    strip.background = element_rect(fill = "grey95", color = "grey80")
  )
ggsave("figs/coexistence_4_samples.png")
ggsave("figs/coexistence_4_samples.pdf")

DM_posterior_coex_2%>%
  group_by(g > 0)%>%
  summarize(count = n())

#synthesis for nutrient uptake without 0.005N data
load(paste0(nu_folder, "VK_posterior_estimation2.rda"))
DM_posterior2 <- inner_join(VK_c_est2%>%
                             ungroup()%>%
                             mutate(mnutrient_fraction = ifelse(nutrient == "NO3", 14/62, ifelse(nutrient == "PO4", 30.974/94.97, NA)),
                                    across(c("Vmax", "Ks"), ~.*mnutrient_fraction),
                                    nutrient = c("NO3" = "N", "PO4"= "P")[.$nutrient]), 
                           post_coup_imp1_p%>%
                             mutate(ploidy = factor(ploidy, labels = c("diploid", "tetraploid"))),
                           by = c("nutrient", "ploidy", ".draw"))%>%
  mutate(qmin = exp(logqmin),
         R_star = Ks * r * qmin * m / (Vmax * (r-m) - r * qmin *m),
         m_uptake = Vmax * R_star/(R_star + Ks))
DM_posterior2_w <- DM_posterior2%>%
  pivot_wider(names_from = nutrient, values_from = c(R_star, m_uptake, Ks, Vmax), id_cols = c(ploidy, .draw))


DM_posterior2_s <- DM_posterior2_w%>%
  group_by(ploidy)%>%
  summarise(across(.cols = 2:9, .fns = c(median = median, Q_0.04 = ~quantile(., prob = 0.04), Q_0.96 = ~quantile(., prob = 0.96)), .names = "{.col}_{.fn}"))%>%
  mutate(R_star_N_max = max(R_star_N_median), R_star_P_max = max(R_star_P_median),
         m_uptake_N_coex = Vmax_N_median*R_star_N_max/(R_star_N_max+Ks_N_median), 
         m_uptake_P_coex = Vmax_P_median*R_star_P_max/(R_star_P_max+Ks_P_median),
         slope_coex = m_uptake_P_coex/m_uptake_N_coex)


DM_posterior2_s%>%ggplot(aes(x = R_star_N_median,  y = R_star_P_median, color = ploidy))+
  geom_point(size = 4)+
  geom_errorbar(aes(ymin = R_star_P_Q_0.04, ymax = R_star_P_Q_0.96), width = 0.00001)+
  geom_errorbar(aes(xmin = R_star_N_Q_0.04, xmax = R_star_N_Q_0.96), width = 0.0000002)+
  geom_segment(aes(xend = 0.0004, yend = R_star_P_median))+
  geom_segment(aes(xend = R_star_N_median, yend = 1e-5))+
  geom_abline(aes(slope = m_uptake_P_median/m_uptake_N_median, intercept = R_star_P_median-R_star_N_median*m_uptake_P_median/m_uptake_N_median, color = ploidy), linetype = 2)+
  #geom_abline(aes(slope = slope_coex, intercept = R_star_P_max-R_star_N_max*slope_coex, color = ploidy), linetype = 2, size = 1)+
  #geom_segment(aes(xend = pmin(0.0004, R_star_N_median + (1e-5-R_star_P_median)/m_uptake_P_median*m_uptake_N_median),
  #                 yend = pmin(1e-05, R_star_P_median + (0.0004-R_star_N_median)*m_uptake_P_median/m_uptake_N_median)),
  #             linetype = 2)+
  labs(title = "competition for limited essential nutrients without 0.005N", x = bquote("Nitrogen concentration "(mg/l)), y = bquote("Phosphorous concentration "(mg/l)))+
  scale_color_brewer(palette = "Dark2") +
  scale_fill_brewer(palette = "Dark2") +
  theme_bw(base_size = 12) +
  theme(
    legend.position = "bottom",
    strip.background = element_rect(fill = "grey95", color = "grey80")
  )
ggsave("figs/synthesis_median2.png")
ggsave("figs/synthesis_median2.pdf")

DM_posterior2_coex <- DM_posterior2_w%>%
  mutate(across(3:4, ~ifelse(ploidy == "diploid", -1*., .), .names = "{.col}_"))%>%
  group_by(.draw)%>%
  summarise(across(c("R_star_N_", "R_star_P_"), sum, .names = "{.col}d"))%>%
  right_join(DM_posterior2_w)%>%
  #filter for draws where coexistence condition 1 is met: ZNGIs cross, 
  #true if the both cytotypes have the highest R* for one but the lowest for the other nutrient
  #or, if the difference between R* of different cytotypes is negative for one and positive for the other nutrient
  filter((R_star_N_d>0) == (R_star_P_d<0))%>%
  group_by(ploidy)%>%
  mutate(across(4:7, .fns = c(median = median), .names = "{.col}_{.fn}"))


DM_posterior2_coex_ <- DM_posterior2_coex%>%
  group_by(.draw)%>%
  mutate(R_star_N_max = max(R_star_N), R_star_P_max = max(R_star_P),
         m_uptake_N_coex = Vmax_N*R_star_N_max/(R_star_N_max+Ks_N), 
         m_uptake_P_coex = Vmax_P*R_star_P_max/(R_star_P_max+Ks_P),
         slope_coex = m_uptake_P_coex/m_uptake_N_coex)
DM_posterior2_coex_%>%
  group_by(R_star_N_d<0)%>%
  summarize(count = n())


DM_posterior2_coex_2 <- DM_posterior2_coex_%>%
  summarize(slope_d = sum(ifelse(ploidy == "diploid", -1*slope_coex, slope_coex)))%>%
  right_join(DM_posterior2_coex_)%>%
  #filter for draws where coexistence condition 2 is met: relative higher uptake of the most limiting nutrient compared to other cytotype
  #true if slope of the cytotype with highest R* in fosfor is also higher than the slope of the other cytotype
  #or, if the difference in slope has the same sign as the difference in R* of P
  mutate(self_limiting = slope_d*R_star_P_d > 0)%>%
  filter(self_limiting)

#synthesis for nutrient uptake without 0.005N data
DM_posterior3 <- inner_join(VK_c_est3%>%
                              ungroup()%>%
                              mutate(mnutrient_fraction = ifelse(nutrient == "NO3", 14/62, ifelse(nutrient == "PO4", 30.974/94.97, NA)),
                                     across(c("Vmax", "Ks"), ~.*mnutrient_fraction),
                                     nutrient = c("NO3" = "N", "PO4"= "P")[.$nutrient]), 
                            post_coup_imp1_p%>%
                              mutate(ploidy = factor(ploidy, labels = c("diploid", "tetraploid"))),
                            by = c("nutrient", "ploidy", ".draw"))%>%
  mutate(qmin = exp(logqmin),
         R_star = Ks * r * qmin * m / (Vmax * (r-m) - r * qmin *m),
         m_uptake = Vmax * R_star/(R_star + Ks))
DM_posterior3_w <- DM_posterior3%>%
  pivot_wider(names_from = nutrient, values_from = c(R_star, m_uptake, Ks, Vmax), id_cols = c(ploidy, .draw))


DM_posterior3_s <- DM_posterior3_w%>%
  group_by(ploidy)%>%
  summarise(across(.cols = 2:9, .fns = c(median = median, Q_0.04 = ~quantile(., prob = 0.04), Q_0.96 = ~quantile(., prob = 0.96)), .names = "{.col}_{.fn}"))%>%
  mutate(R_star_N_max = max(R_star_N_median), R_star_P_max = max(R_star_P_median),
         m_uptake_N_coex = Vmax_N_median*R_star_N_max/(R_star_N_max+Ks_N_median), 
         m_uptake_P_coex = Vmax_P_median*R_star_P_max/(R_star_P_max+Ks_P_median),
         slope_coex = m_uptake_P_coex/m_uptake_N_coex)


DM_posterior3_s%>%ggplot(aes(x = R_star_N_median,  y = R_star_P_median, color = ploidy))+
  geom_point(size = 4)+
  geom_errorbar(aes(ymin = R_star_P_Q_0.04, ymax = R_star_P_Q_0.96), width = 0.0001)+
  geom_errorbar(aes(xmin = pmax(0, R_star_N_Q_0.04), xmax = R_star_N_Q_0.96), width = 0.0000005)+
  geom_segment(aes(xend = 0.005, yend = R_star_P_median))+
  geom_segment(aes(xend = R_star_N_median, yend = 2e-5))+
  geom_abline(aes(slope = m_uptake_P_median/m_uptake_N_median, intercept = R_star_P_median-R_star_N_median*m_uptake_P_median/m_uptake_N_median, color = ploidy), linetype = 2)+
  #geom_segment(aes(xend = pmin(0.0004, R_star_N_median + (1e-5-R_star_P_median)/m_uptake_P_median*m_uptake_N_median),
  #                 yend = pmin(1e-05, R_star_P_median + (0.0004-R_star_N_median)*m_uptake_P_median/m_uptake_N_median)),
  #             linetype = 2)+
  labs(title = "competition for limited essential nutrients without 0.02N", x = bquote("Nitrogen supply "(mg/l)), y = bquote("Phosphorous supply "(mg/l)))+
  scale_color_brewer(palette = "Dark2") +
  scale_fill_brewer(palette = "Dark2") +
  theme_bw(base_size = 12) +
  theme(
    legend.position = "bottom",
    strip.background = element_rect(fill = "grey95", color = "grey80")
  )

DM_posterior3_s%>%ggplot(aes(x = R_star_N_median,  y = R_star_P_median, color = ploidy))+
  geom_point(size = 4)+
  geom_errorbar(aes(ymin = R_star_P_Q_0.04, ymax = R_star_P_Q_0.96), width = 0.0001)+
  geom_errorbar(aes(xmin = pmax(0, R_star_N_Q_0.04), xmax = R_star_N_Q_0.96), width = 0.0000005)+
  geom_segment(aes(x = pmax(0, R_star_N_Q_0.04), xend = 0.005, yend = R_star_P_median))+
  geom_segment(aes(xend = R_star_N_median, yend = 2e-5))+
  geom_abline(aes(slope = m_uptake_P_median/m_uptake_N_median, intercept = R_star_P_median-R_star_N_median*m_uptake_P_median/m_uptake_N_median, color = ploidy), linetype = 2)+
  #geom_segment(aes(xend = pmin(0.0004, R_star_N_median + (1e-5-R_star_P_median)/m_uptake_P_median*m_uptake_N_median),
  #                 yend = pmin(1e-05, R_star_P_median + (0.0004-R_star_N_median)*m_uptake_P_median/m_uptake_N_median)),
  #             linetype = 2)+
  lims(x = c(NA, 0.005))+
  labs(title = "competition for limited essential nutrients without 0.02N", x = bquote("Nitrogen concentration "(mg/l)), y = bquote("Phosphorous concentration "(mg/l)))+
  scale_color_brewer(palette = "Dark2") +
  scale_fill_brewer(palette = "Dark2") +
  theme_bw(base_size = 12) +
  theme(
    legend.position = "bottom",
    strip.background = element_rect(fill = "grey95", color = "grey80")
  )
ggsave("figs/synthesis_median3.png")
ggsave("figs/synthesis_median3.pdf")

DM_posterior3_coex <- DM_posterior3_w%>%
  mutate(across(3:4, ~ifelse(ploidy == "diploid", -1*., .), .names = "{.col}_"))%>%
  group_by(.draw)%>%
  summarise(across(c("R_star_N_", "R_star_P_"), sum, .names = "{.col}d"))%>%
  right_join(DM_posterior3_w)%>%
  #filter for draws where coexistence condition 1 is met: ZNGIs cross, 
  #true if the both cytotypes have the highest R* for one but the lowest for the other nutrient
  #or, if the difference between R* of different cytotypes is negative for one and positive for the other nutrient
  filter((R_star_N_d>0) == (R_star_P_d<0))%>%
  group_by(ploidy)%>%
  mutate(across(4:7, .fns = c(median = median), .names = "{.col}_{.fn}"))


DM_posterior3_coex_ <- DM_posterior3_coex%>%
  group_by(.draw)%>%
  mutate(R_star_N_max = max(R_star_N), R_star_P_max = max(R_star_P),
         m_uptake_N_coex = Vmax_N*R_star_N_max/(R_star_N_max+Ks_N), 
         m_uptake_P_coex = Vmax_P*R_star_P_max/(R_star_P_max+Ks_P),
         slope_coex = m_uptake_P_coex/m_uptake_N_coex)
DM_posterior3_coex_%>%
  group_by(R_star_N_d<0)%>%
  summarize(count = n())


DM_posterior3_coex_2 <- DM_posterior3_coex_%>%
  summarize(slope_d = sum(ifelse(ploidy == "diploid", -1*slope_coex, slope_coex)))%>%
  right_join(DM_posterior3_coex_)%>%
  #filter for draws where coexistence condition 2 is met: relative higher uptake of the most limiting nutrient compared to other cytotype
  #true if slope of the cytotype with highest R* in fosfor is also higher than the slope of the other cytotype
  #or, if the difference in slope has the same sign as the difference in R* of P
  mutate(self_limiting = slope_d*R_star_P_d > 0)%>%
  filter(self_limiting)