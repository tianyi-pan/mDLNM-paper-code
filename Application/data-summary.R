## load packages
library(tidyverse)
library(dplyr)
library(mgcv)
library(lubridate) # for Day Of Week (DOW)
library(ggplot2)
theme_set(theme_bw())
theme_replace(panel.grid.major = element_blank(), panel.grid.minor = element_blank())
GGPLOTTEXTSIZE <- 35
GGPLOTSTSIZE <- 40
GGPLOTLEGENDSIZE <- 23
PLOTWIDTH <- 12
PLOTHEIGHT <- 9




region.choose <- "center"
response.type <- "mort_all_count"
exposure.choose <- "PM25_O3_NO2"
dataname <- file.path("data", paste0("NAPS_",exposure.choose, "_", response.type, "_data.RData"))
load(file = dataname)
dat.fit <- filter(dat.fit.all, region == region.choose)


starting.date <- as.Date("2001-01-01")

dat.fit <- filter(dat.fit, (date >= starting.date))
dat.fit$date.num <- as.numeric(difftime(dat.fit$date, starting.date, units = "days"))

if(response.type %in% c("mort_all_count", "mort_cir_count", "mort_Pulm_count")) {
    dat.fit <- filter(dat.fit, (date <= as.Date("2015-12-31")))
}


dat.fit <- dat.fit %>% mutate(y = replace_na(y, 0))
    

cat(length(as.character(unique(dat.fit$CD))), " CDs: \n")
cat(as.character(unique(dat.fit$CD)), "\n")

dat.fit <- dat.fit %>% mutate(y = replace_na(y, 0))

PM25.mean <- mean(dat.fit$PM25)
PM25.sd <- sd(dat.fit$PM25)
dat.fit$PM25.std <- (dat.fit$PM25 - PM25.mean)/PM25.sd
O3.mean <- mean(dat.fit$O3)
O3.sd <- sd(dat.fit$O3)
dat.fit$O3.std <- (dat.fit$O3 - O3.mean)/O3.sd
NO2.mean <- mean(dat.fit$NO2)
NO2.sd <- sd(dat.fit$NO2)
dat.fit$NO2.std <- (dat.fit$NO2 - NO2.mean)/NO2.sd

dat.fit$t <- dat.fit$date.num

dat.fit$CD <- as.character(dat.fit$CD)

# CD.list <- as.character(unique(dat.fit$CD))
CD.list <- c("CD3520", "CD3521", "CD3519", "CD3506", "CD3518", "CD3525", "CD3530", "CD3524",
  "CD3539", "CD3543", "CD3526", "CD3537", "CD3553", "CD3558", "CD3529", "CD3515",
  "CD3538", "CD3557", "CD3528", "CD3548")
CD_dir <- c(
  CD3506 = "Ottawa",
  CD3515 = "Peterborough",
  CD3518 = "Durham",
  CD3519 = "York",
  CD3520 = "Toronto",
  CD3521 = "Peel",
  CD3524 = "Halton",
  CD3525 = "Hamilton",
  CD3526 = "Niagara",
  CD3528 = "Haldimand-Norfolk",
  CD3529 = "Brant",
  CD3530 = "Waterloo",
  CD3537 = "Essex",
  CD3538 = "Lambton",
  CD3539 = "Middlesex",
  CD3543 = "Simcoe",
  CD3548 = "Nipissing",
#   CD3553 = "Greater Sudbury / Grand Sudbury",
  CD3553 = "Greater Sudbury",
  CD3557 = "Algoma",
  CD3558 = "Thunder Bay"
)
CD_name_list <- unname(CD_dir[CD.list])



##### 1. exposure summary ###############
exposure.summary <- lapply(CD.list, function(cd) {
    cat(cd, "\n")
    dat.fit.cd <- filter(dat.fit, CD == cd)
    
    newdat_m <- data.frame(
        month = seq(1, 12, length.out = 200),
        t     = median(dat.fit.cd$t) 
    )
    mod.PM25 <- gam(PM25.std~s(t, k = 10) + s(month, bs = "cc", k = 10), data = dat.fit.cd)
    terms_mat.PM25 <- predict(mod.PM25, type = "terms", se.fit = TRUE)
    pred_m.PM25 <- predict(mod.PM25, newdat_m, type = "terms", se.fit = TRUE)
    res.PM25 <- residuals(mod.PM25)

    mod.O3 <- gam(O3.std~s(t, k = 10) + s(month, bs = "cc", k = 10), data = dat.fit.cd)
    pred_m.O3 <- predict(mod.O3, newdat_m, type = "terms", se.fit = TRUE)
    terms_mat.O3 <- predict(mod.O3, type = "terms", se.fit = TRUE)
    res.O3 <- residuals(mod.O3)

    mod.NO2 <- gam(NO2.std~s(t, k = 10) + s(month, bs = "cc", k = 10), data = dat.fit.cd)
    pred_m.NO2 <- predict(mod.NO2, newdat_m, type = "terms", se.fit = TRUE)
    terms_mat.NO2 <- predict(mod.NO2, type = "terms", se.fit = TRUE)
    res.NO2 <- residuals(mod.NO2)



    df.smooth1 <- data.frame(t = c(dat.fit.cd$t, dat.fit.cd$t, dat.fit.cd$t), 
                            month = c(dat.fit.cd$month, dat.fit.cd$month, dat.fit.cd$month),
                            fit = c(terms_mat.PM25$fit[,1], terms_mat.O3$fit[,1], terms_mat.NO2$fit[,1]),
                            lower = c(terms_mat.PM25$fit[,1] - 1.96*terms_mat.PM25$se.fit[,1], 
                                    terms_mat.O3$fit[,1] - 1.96*terms_mat.O3$se.fit[,1], 
                                    terms_mat.NO2$fit[,1] - 1.96*terms_mat.NO2$se.fit[,1]),
                            upper = c(terms_mat.PM25$fit[,1] + 1.96*terms_mat.PM25$se.fit[,1], 
                                    terms_mat.O3$fit[,1] + 1.96*terms_mat.O3$se.fit[,1], 
                                    terms_mat.NO2$fit[,1] + 1.96*terms_mat.NO2$se.fit[,1]),
                            pollutant = factor(rep(c("PM2.5", "O3", "NO2"), each = nrow(dat.fit.cd))),
                            CD = CD_dir[cd])
    
    df.smooth2 <- data.frame(month = c(newdat_m$month, newdat_m$month, newdat_m$month),
                            fit = c(pred_m.PM25$fit[,2], pred_m.O3$fit[,2], pred_m.NO2$fit[,2]),
                            lower = c(pred_m.PM25$fit[,2] - 1.96*pred_m.PM25$se.fit[,2], 
                                    pred_m.O3$fit[,2] - 1.96*pred_m.O3$se.fit[,2], 
                                    pred_m.NO2$fit[,2] - 1.96*pred_m.NO2$se.fit[,2]),
                            upper = c(pred_m.PM25$fit[,2] + 1.96*pred_m.PM25$se.fit[,2], 
                                    pred_m.O3$fit[,2] + 1.96*pred_m.O3$se.fit[,2], 
                                    pred_m.NO2$fit[,2] + 1.96*pred_m.NO2$se.fit[,2]),
                            pollutant = factor(rep(c("PM2.5", "O3", "NO2"), each = nrow(newdat_m))),
                            CD = CD_dir[cd])
    df.res <- data.frame(t = dat.fit.cd$t, 
                         PM25 = res.PM25, O3 = res.O3, NO2 = res.NO2, CD = CD_dir[cd])
    
    return(list(df.smooth1 = df.smooth1, df.smooth2 = df.smooth2, df.res = df.res))
})



df.smooth1 <- do.call(rbind, lapply(exposure.summary, function(x) x$df.smooth1))
df.smooth2 <- do.call(rbind, lapply(exposure.summary, function(x) x$df.smooth2))
df.res <- do.call(rbind, lapply(exposure.summary, function(x) x$df.res))



df.smooth1$CD <- factor(df.smooth1$CD, levels = CD_name_list)
df.smooth1$pollutant <- factor(df.smooth1$pollutant, levels = c("PM2.5", "O3", "NO2"))
df.smooth1$date <- starting.date + days(df.smooth1$t)

df.smooth2$CD <- factor(df.smooth2$CD, levels = CD_name_list)
df.smooth2$pollutant <- factor(df.smooth2$pollutant, levels = c("PM2.5", "O3", "NO2"))

df.res$date <- starting.date + days(df.res$t)




library(colorspace)

CD_colors <- qualitative_hcl(20, palette = "Dark 3")
p <- ggplot(df.smooth1, aes(x = date, y = fit)) + 
    geom_line(aes(color = CD)) + 
    geom_ribbon(aes(ymin = lower, ymax = upper, fill = CD), alpha = 0.2) + 
    facet_wrap(~ pollutant) + # group by CD and exposure type
    labs(x = "Time", y = "f(Time)") + 
    scale_x_date(
      limits = c(as.Date("2001-01-01"), as.Date("2015-12-31")),
      date_breaks = "2 year",
      date_labels = "%Y"
    ) + 
    scale_color_manual(values = CD_colors) + 
    scale_fill_manual(values = CD_colors) + 
    theme(axis.text.x = element_text(size = 30), 
          axis.text.y = element_text(size = 30), 
          axis.title.x = element_text(size = 30), 
          axis.title.y = element_text(size = 30), 
          legend.title = element_blank(),
          strip.text.y = element_text(size = 30),
          strip.text.x = element_text(size = 30),
          legend.position = "bottom",
          legend.box = "horizontal",
          legend.text = element_text(size = 25),
          panel.spacing.y = unit(2, "lines"),
          panel.spacing.x = unit(2, "lines")
    ) + 
    guides(
     fill = guide_legend(nrow = 2, byrow = TRUE),
     color = guide_legend(nrow = 2, byrow = TRUE)
    )

ggsave(filename = file.path("figures/exposures", "trends.pdf"), 
       plot = p, width = 3*PLOTWIDTH, height = PLOTHEIGHT, limitsize = FALSE)





# CD_colors <- viridis::viridis(21, option = "D")

CD_colors <- qualitative_hcl(20, palette = "Dark 3")
p <- ggplot(df.smooth2, aes(x = month, y = fit)) + 
    facet_wrap(~pollutant) + 
    geom_line(aes(color = CD)) + 
    geom_ribbon(aes(ymin = lower, ymax = upper, fill = CD), alpha = 0.2) + 
    labs(x = "", y = "f(Month)") + 
    scale_x_continuous(
        breaks = 1:12,
        labels = month.abb,
        limits = c(1, 12),
        expand = expansion(mult = c(0, 0.05)) 
    ) + 
    scale_color_manual(values = CD_colors) + 
    scale_fill_manual(values = CD_colors) + 
    theme(axis.text.x = element_text(size = 30), 
          axis.text.y = element_text(size = 30), 
          axis.title.x = element_text(size = 30), 
          axis.title.y = element_text(size = 30), 
          legend.title = element_blank(),
          strip.text.y = element_text(size = 30),
          strip.text.x = element_text(size = 30),
          legend.position = "bottom",
          legend.box = "horizontal",
          legend.text = element_text(size = 25),
          panel.spacing.y = unit(2, "lines"),
          panel.spacing.x = unit(2, "lines")
    ) + 
    guides(
     fill = guide_legend(nrow = 2, byrow = TRUE),
     color = guide_legend(nrow = 2, byrow = TRUE)
    )
          

ggsave(filename = file.path("figures/exposures", "seasonality.pdf"), 
       plot = p, width = 3*PLOTWIDTH, height = PLOTHEIGHT, limitsize = FALSE)



corr.df <- df.res %>% group_by(CD) %>% summarise(cor_PM25_O3 = cor(PM25, O3), 
                            cor_PM25_NO2 = cor(PM25, NO2), 
                            cor_O3_NO2 = cor(O3, NO2))
corr.df$CD <- factor(corr.df$CD, levels = CD_name_list)
library(scales)


corr_long <- corr.df %>%
  pivot_longer(
    cols = starts_with("cor_"),
    names_to = "pair",
    values_to = "cor"
  ) %>%
  mutate(
    pair = recode(pair,
                  cor_PM25_O3  = "PM2.5 vs O3",
                  cor_PM25_NO2 = "PM2.5 vs NO2",
                  cor_O3_NO2   = "O3 vs NO2")
  )

p_corr <- ggplot(corr_long, aes(x = pair, y = CD, fill = cor)) +
  geom_tile(color = "white", linewidth = 0.3) +
  scale_fill_gradient2(
    low = "blue", mid = "white", high = "red",
    midpoint = 0,
    limits = c(-1, 1),
    name = "Correlation"
  ) +
  geom_text(aes(label = number(cor, accuracy = 0.01)), size = 3) +
  theme_bw() +
  theme(
    axis.title = element_blank(),
    panel.grid = element_blank(),
    legend.position = "bottom",
    axis.text.x = element_text(size = 12),
    axis.text.y = element_text(size = 10)
  ) + 
  scale_y_discrete(limits = rev)

ggsave(filename = file.path("figures/exposures", "corr.pdf"), 
       plot = p_corr, width = 8, height = PLOTHEIGHT, limitsize = FALSE)



## distribution of exposures by year

dat.fit.byyear <- bind_rows(
    dat.fit %>% mutate(overall = FALSE, year = as.character(year(date))),
    dat.fit %>% mutate(overall = TRUE, year = "Overall")
)
dat.fit.byyear$year <- factor(dat.fit.byyear$year, levels = c(as.character(2001:2015), "Overall"))



p <- ggplot(dat.fit.byyear, aes(x = year, y = PM25)) +
    geom_boxplot(aes(fill = overall), outliers = FALSE, staplewidth = 0.5) +
    scale_fill_manual(values = c("FALSE" = "grey", "TRUE" = "skyblue")) +
    labs(x = "Year", y = "PM2.5",
        title = "Distribution of PM2.5 Concentrations by Year") +
    theme_bw() + 
    theme(plot.title = element_text(size = 0.8*GGPLOTSTSIZE), #, face = "bold"
        axis.text.y = element_text(size = 0.6*GGPLOTTEXTSIZE),
        axis.text.x = element_text(size = 0.6*GGPLOTTEXTSIZE),
        axis.title.x = element_text(size = 0.6*GGPLOTTEXTSIZE),
        axis.title.y = element_text(size = 0.6*GGPLOTTEXTSIZE),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "none"
        ) + 
    geom_hline(yintercept = quantile(dat.fit$PM25, 0.25), linetype = "dashed", color = "blue", linewidth = 1) +
    geom_hline(yintercept = quantile(dat.fit$PM25, 0.75), linetype = "dashed", color = "blue", linewidth = 1)
    
ggsave(paste0("figures/exposures/PM25-boxplot-byyear.pdf"), plot = p, width = 18, height = 8)




p <- ggplot(dat.fit.byyear, aes(x = year, y = O3)) +
    geom_boxplot(aes(fill = overall), outliers = FALSE, staplewidth = 0.5) +
    scale_fill_manual(values = c("FALSE" = "grey", "TRUE" = "skyblue")) +
    labs(x = "Year", y = "O3",
        title = "Distribution of O3 Concentrations by Year") +
    theme_bw() + 
    theme(plot.title = element_text(size = 0.8*GGPLOTSTSIZE), #, face = "bold"
        axis.text.y = element_text(size = 0.6*GGPLOTTEXTSIZE),
        axis.text.x = element_text(size = 0.6*GGPLOTTEXTSIZE),
        axis.title.x = element_text(size = 0.6*GGPLOTTEXTSIZE),
        axis.title.y = element_text(size = 0.6*GGPLOTTEXTSIZE),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "none"
        ) + 
    geom_hline(yintercept = quantile(dat.fit$O3, 0.25), linetype = "dashed", color = "blue", linewidth = 1) +
    geom_hline(yintercept = quantile(dat.fit$O3, 0.75), linetype = "dashed", color = "blue", linewidth = 1)
    
ggsave(paste0("figures/exposures/O3-boxplot-byyear.pdf"), plot = p, width = 18, height = 8)




p <- ggplot(dat.fit.byyear, aes(x = year, y = NO2)) +
    geom_boxplot(aes(fill = overall), outliers = FALSE, staplewidth = 0.5) +
    scale_fill_manual(values = c("FALSE" = "grey", "TRUE" = "skyblue")) +
    labs(x = "Year", y = "NO2",
        title = "Distribution of NO2 Concentrations by Year") +
    theme_bw() + 
    theme(plot.title = element_text(size = 0.8*GGPLOTSTSIZE), #, face = "bold"
        axis.text.y = element_text(size = 0.6*GGPLOTTEXTSIZE),
        axis.text.x = element_text(size = 0.6*GGPLOTTEXTSIZE),
        axis.title.x = element_text(size = 0.6*GGPLOTTEXTSIZE),
        axis.title.y = element_text(size = 0.6*GGPLOTTEXTSIZE),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "none"
        ) + 
    geom_hline(yintercept = quantile(dat.fit$NO2, 0.25), linetype = "dashed", color = "blue", linewidth = 1) +
    geom_hline(yintercept = quantile(dat.fit$NO2, 0.75), linetype = "dashed", color = "blue", linewidth = 1)
    
ggsave(paste0("figures/exposures/NO2-boxplot-byyear.pdf"), plot = p, width = 18, height = 8)


dat.fit.byyear %>% group_by(year) %>% summarise(
    PM25_25 = quantile(PM25, 0.25),
    PM25_75 = quantile(PM25, 0.75),
    PM25_median = median(PM25),
    O3_25 = quantile(O3, 0.25),
    O3_75 = quantile(O3, 0.75),
    O3_median = median(O3),
    NO2_25 = quantile(NO2, 0.25),
    NO2_75 = quantile(NO2, 0.75),
    NO2_median = median(NO2)
) %>% print(n = 100, width = Inf)
######## 2. summary table #######################
## obtain data 

dat.list <- lapply(c("mort_all_count", "mort_cir_count", "mort_Pulm_count"), function(response.type) {
    dataname <- file.path("data", paste0("NAPS_",exposure.choose, "_", response.type, "_data.RData"))
    load(file = dataname)
    dat.fit <- filter(dat.fit.all, region == region.choose)
    starting.date <- as.Date("2001-01-01")
    dat.fit <- filter(dat.fit, (date >= starting.date))
    dat.fit$date.num <- as.numeric(difftime(dat.fit$date, starting.date, units = "days"))

    if(response.type %in% c("mort_all_count", "mort_cir_count", "mort_Pulm_count")) {
        dat.fit <- filter(dat.fit, (date <= as.Date("2015-12-31")))
    }
    dat.fit <- dat.fit %>% mutate(y = replace_na(y, 0))

    dat.fit[[response.type]] <- dat.fit$y
    return(dat.fit)
})


dat.summ <- dat.list[[1]]
dat.summ$mort_cir_count <- dat.list[[2]]$mort_cir_count
dat.summ$mort_Pulm_count <- dat.list[[3]]$mort_Pulm_count
dat.summ$CD <- as.character(dat.summ$CD)
# for each CD, summarize the following: 
# 1. annual average of population
# 2. average of mortality count
# 3. average of mortality rate (mortality count / population)
# 4. average of each pollutant (PM2.5, O3, NO2)
# 5. starting date 
# 6. average of temperature

dat.summ <- dat.summ %>% mutate(year = year(date), population = exp(logpop))
dat.summ.table <- dat.summ %>% group_by(CD) %>% summarise(
                    mort_all_mean = mean(mort_all_count), 
                    mort_cir_mean = mean(mort_cir_count), 
                    mort_Pulm_mean = mean(mort_Pulm_count), 
                    mort_all_rate = mean(mort_all_count/population) * 100000, 
                    mort_cir_rate = mean(mort_cir_count/population) * 100000, 
                    mort_Pulm_rate = mean(mort_Pulm_count/population) * 100000,
                    PM25_mean = mean(PM25),
                    O3_mean = mean(O3),
                    NO2_mean = mean(NO2),
                    temp_mean = mean(temp),
                    start_date = min(date),
                    end_date = max(date)
                )
dat.summ.pop <- dat.summ %>% group_by(CD, year) %>% summarise(population = first(population))
dat.summ.pop <- dat.summ.pop %>% group_by(CD) %>% summarise(population_mean = mean(population))
dat.summ.table <- left_join(dat.summ.table, dat.summ.pop, by = "CD")


dat.summ.table <- dat.summ.table %>% mutate(CD_name = CD_dir[CD])
dat.summ.table %>% select(CD_name, start_date, population_mean, 
                          mort_all_mean, mort_all_rate, 
                          mort_cir_mean, mort_cir_rate, 
                          mort_Pulm_mean, mort_Pulm_rate,
                          PM25_mean, O3_mean, NO2_mean, temp_mean) %>% print(n = 100, width = Inf)

dat.summ.table %>% arrange(desc(population_mean)) %>% select(CD) %>% c()
dat.summ.table %>% arrange(desc(population_mean)) %>% select(CD_name, start_date, end_date) %>% print(n = 100)

dat.summ.overall <- dat.summ %>% summarise(
                    mort_all_mean = mean(mort_all_count), 
                    mort_cir_mean = mean(mort_cir_count), 
                    mort_Pulm_mean = mean(mort_Pulm_count), 
                    mort_all_rate = mean(mort_all_count/population) * 100000, 
                    mort_cir_rate = mean(mort_cir_count/population) * 100000, 
                    mort_Pulm_rate = mean(mort_Pulm_count/population) * 100000,
                    PM25_mean = mean(PM25),
                    O3_mean = mean(O3),
                    NO2_mean = mean(NO2),
                    temp_mean = mean(temp),
                    start_date = min(date),
                    end_date = max(date)
                )

dat.summ.pop.overall <- dat.summ %>% group_by(year) %>% summarise(population = first(population))
dat.summ.pop.overall <- dat.summ.pop.overall %>% summarise(population_mean = mean(population))
dat.summ.overall
dat.summ.pop.overall


####### 2.1 plot mortality rate #########
dat.summ <- dat.list[[1]]
dat.summ$mort_cir_count <- dat.list[[2]]$mort_cir_count
dat.summ$mort_Pulm_count <- dat.list[[3]]$mort_Pulm_count
dat.summ$CD <- as.character(dat.summ$CD)

dat.summ <- dat.summ %>% mutate(year = year(date), population = exp(logpop))
dat.summ %>% group_by(year) %>% summarise(
    population = first(population)
)

dat.summ.rate <- dat.summ %>% mutate(mort_all_rate = mort_all_count/population * 100000, 
                            mort_cir_rate = mort_cir_count/population * 100000, 
                            mort_Pulm_rate = mort_Pulm_count/population * 100000,
                            mort_NCP_rate = mort_all_rate-mort_cir_rate-mort_Pulm_rate)
dat.summ.rate <- dat.summ.rate %>% mutate(CD_name = CD_dir[CD])
dat.summ.rate$CD_name <- factor(dat.summ.rate$CD_name, levels = CD_name_list)

# dat.summ.rate %>% 
#     select(date, population, mort_all_count, mort_all_rate) %>% as_tibble()

# draw box plot of mortality rate by year by CD. each row is a CD, a sinlge column
p <- ggplot(dat.summ.rate, aes(x = factor(year), y = mort_all_rate)) +
    geom_boxplot(outliers = FALSE, staplewidth = 0.5) +
    facet_wrap(~ CD_name, ncol = 2) + 
    labs(x = "Year", y = "All-cause Mortality Rate (per 100,000)",
        title = "Distribution of All-cause Mortality Rates by Year") +
    theme_bw() + 
    theme(plot.title = element_text(size = 0.6*GGPLOTSTSIZE), #, face = "bold"
        axis.text.y = element_text(size = 0.6*GGPLOTTEXTSIZE),
        axis.text.x = element_text(size = 0.4*GGPLOTTEXTSIZE),
        axis.title.x = element_text(size = 0.6*GGPLOTTEXTSIZE),
        axis.title.y = element_text(size = 0.6*GGPLOTTEXTSIZE),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "none",
        strip.text = element_text(size = 15)
        )
ggsave(plot = p, filename = file.path("figures/outcomes", "all_mortality_rate_byyear.pdf"),
        width = 16, height = 20)

p <- ggplot(dat.summ.rate, aes(x = factor(year), y = mort_cir_rate)) +
    geom_boxplot(outliers = FALSE, staplewidth = 0.5) +
    facet_wrap(~ CD_name, ncol = 2) + 
    labs(x = "Year", y = "Circulatory Mortality Rate (per 100,000)",
        title = "Distribution of Circulatory Mortality Rates by Year") +
    theme_bw() + 
    theme(plot.title = element_text(size = 0.6*GGPLOTSTSIZE), #, face = "bold"
        axis.text.y = element_text(size = 0.6*GGPLOTTEXTSIZE),
        axis.text.x = element_text(size = 0.4*GGPLOTTEXTSIZE),
        axis.title.x = element_text(size = 0.6*GGPLOTTEXTSIZE),
        axis.title.y = element_text(size = 0.6*GGPLOTTEXTSIZE),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "none",
        strip.text.y = element_text(size = 20)
        )
ggsave(plot = p, filename = file.path("figures/outcomes", "cir_mortality_rate_byyear.pdf"),
        width = 16, height = 20)


p <- ggplot(dat.summ.rate, aes(x = factor(year), y = mort_Pulm_rate)) +
    geom_boxplot(outliers = FALSE, staplewidth = 0.5) +
    facet_wrap(~ CD_name, ncol = 2) + 
    labs(x = "Year", y = "Respiratory Mortality Rate (per 100,000)",
        title = "Distribution of Respiratory Mortality Rates by Year") +
    theme_bw() + 
    theme(plot.title = element_text(size = 0.6*GGPLOTSTSIZE), #, face = "bold"
        axis.text.y = element_text(size = 0.6*GGPLOTTEXTSIZE),
        axis.text.x = element_text(size = 0.4*GGPLOTTEXTSIZE),
        axis.title.x = element_text(size = 0.6*GGPLOTTEXTSIZE),
        axis.title.y = element_text(size = 0.6*GGPLOTTEXTSIZE),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "none",
        strip.text.y = element_text(size = 20)
        )
ggsave(plot = p, filename = file.path("figures/outcomes", "Pulm_mortality_rate_byyear.pdf"),
        width = 16, height = 20)
