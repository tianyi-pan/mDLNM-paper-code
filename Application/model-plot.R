## load packages
library(tidyverse)
library(dplyr)
library(mgcv)
library(lubridate) # for Day Of Week (DOW)

library(mDLNM)



region.choose <- "center"
## draw figures
library(ggplot2)
theme_set(theme_bw())
theme_replace(panel.grid.major = element_blank(), panel.grid.minor = element_blank())
GGPLOTTEXTSIZE <- 35
GGPLOTSTSIZE <- 40
GGPLOTLEGENDSIZE <- 23
PLOTWIDTH <- 12
PLOTHEIGHT <- 9

library(ggfortify)
library(ggpubr)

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

for (response.type in c("mort_all_count", "mort_cir_count", "mort_Pulm_count")) {


    exposure.choose <- "PM25_O3_NO2"


    switch(response.type,
            "mort_all_count" = {response.label <- "All-Cause Mortality"},
            "mort_cir_count" = {response.label <- "Circulatory Mortality"},
            "mort_Pulm_count" = {response.label <- "Respiratory Mortality"}, 
            "morb_all_count" = {response.label <- "All-Cause Hospitalization"},
            "morb_cir_count" = {response.label <- "Circulatory Hospitalization"},
            "morb_Pulm_count" = {response.label <- "Respiratory Hospitalization"}
    )

    ### ACME-DLNM #############
    modelname <- file.path("results", paste0("NAPS_SIaceDLNM_maxL14_",region.choose, "_", response.type, "_", exposure.choose, ".RData"))
    if(file.exists(modelname)) {
        cat("Load model data")
        load(modelname)


        dat.fit.draw <- filter(dat.fit, date <= "2015-12-31")
        Q1 <- sum(results$point$index * c(quantile(dat.fit.draw$PM25.std, 0.25), quantile(dat.fit.draw$O3.std, 0.25), quantile(dat.fit.draw$NO2.std, 0.25)))
        Q3 <- sum(results$point$index * c(quantile(dat.fit.draw$PM25.std, 0.75), quantile(dat.fit.draw$O3.std, 0.75), quantile(dat.fit.draw$NO2.std, 0.75)))

        wl.fit <- function(lnew) c(1, SIaceDLNM:::Bsplinevec2Con(lnew, results$data$knots_w, 4, results$data$Zw %*% results$data$Uwpen)) %*% results$point$alpha_w
        wl.fit <- Vectorize(wl.fit)
        wl.sum <- integrate(wl.fit, lower = 0, upper = 14)$value 

        E.Q1 <- wl.sum*Q1


        summ <- summary(results, plot = FALSE, E0 = E.Q1)


        pw1 <- ggplot(data = summ$est$wl, aes(x = l, y = mode))
        pw1 <- pw1 + #geom_line(aes(x = l, y = ul), linetype = "dashed", linewidth = 1.5, alpha = 0.7, color = "#2c7bb6") + 
            #geom_line(aes(x = l, y = ll), linetype = "dashed", linewidth = 1.5, alpha = 0.7, color = "#2c7bb6")
            geom_ribbon(aes(x = l, ymax = ul, ymin = ll), alpha = 0.6, fill = "grey")
        pw1 <- pw1 + geom_line(linewidth = 2, color = "black")
        pw1 <- pw1 + xlab("Lag") + ylab("Weight")
        pw1 <- pw1 + theme(text = element_text(size = GGPLOTTEXTSIZE),
            legend.text=element_text(size=GGPLOTLEGENDSIZE),
            plot.title = element_text(size = GGPLOTSTSIZE, face = "bold"),
            plot.subtitle=element_text(size=GGPLOTSTSIZE, face = "bold"),
            legend.spacing.y = unit(0.3, 'cm') )
            # ylim(c(-1,1.1))
        pw1 <- pw1 + geom_hline(yintercept = 0, linewidth = 1, alpha = 0.7) + 
            scale_x_continuous(breaks=seq(0,results$data$maxL,1))
        # pw1 <- pw1 + labs(subtitle = paste0("Single Index ACE-DLNM"), #: PM2.5, O3, NO2
        #                        title = response.label)
        pw1 <- pw1 + labs(subtitle = "Lag Weight w")
        ggsave(pw1, file = file.path("figures/", paste0("NAPS-acmeDLNM-", region.choose, "-", response.type, "-max14", "-w.pdf")), width = PLOTWIDTH, height = PLOTHEIGHT)

        draw.fE <- summ$est$fE0
        pf1 <- ggplot(data = draw.fE, aes(x = E, y = mode))
        pf1 <- pf1 + geom_ribbon(aes(ymax = ul, ymin = ll), alpha = 0.6, fill = "grey")
        pf1 <- pf1 + geom_line(linewidth = 2, color = "black")
        pf1 <- pf1 + ylab("f") + xlab("Cumulative Index")
        pf1 <- pf1 + theme(text = element_text(size = GGPLOTTEXTSIZE),
            legend.text=element_text(size=GGPLOTLEGENDSIZE),
            plot.title = element_text(size = GGPLOTSTSIZE, face = "bold"),
            plot.subtitle=element_text(size=GGPLOTSTSIZE, face = "bold"),
            legend.spacing.y = unit(0.3, 'cm') ) + 
            geom_hline(yintercept = 0, linewidth = 1, alpha = 0.7) 

            # ylim(c(-0.06, 0.03))
            # xlim(c(x.ll, x.ul))

        # pf1 <- pf1 + labs(subtitle = paste0("Single Index ACE-DLNM"),
        #                   title = response.label)

        pf1 <- pf1 + labs(subtitle = "Association Function f")
                            

        ggsave(pf1, file = file.path("figures/", paste0("NAPS-acmeDLNM-", region.choose, "-", response.type, "-max14", "-f.pdf")), width = PLOTWIDTH, height = PLOTHEIGHT)



        point <- results$point$index
        CI <- apply(results$CI.sample$index_sample, 2, function(col.) quantile(col., c(0.025, 0.975)))


        df <- data.frame(
            x = factor(c("PM25", "O3", "NO2"), levels = c("PM25", "O3", "NO2")),
            estimate = point,
            lower = CI[1, ],
            upper = CI[2, ]
        )

        p <- ggplot(df, aes(x = x, y = estimate)) +
            geom_point(size = 8) +
            geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.2, linewidth = 2) +
            #   labs(x = NULL, y = "Index Weight", subtitle = "Single Index ACE-DLNM",
            #            title = response.label) +
            labs(x = NULL, y = "Index Weight", subtitle = "Index Weight") +
            theme(text = element_text(size = GGPLOTTEXTSIZE),
                    legend.text=element_text(size=GGPLOTLEGENDSIZE),
                    plot.title = element_text(size = GGPLOTSTSIZE, face = "bold"),
                    plot.subtitle=element_text(size=GGPLOTSTSIZE, face = "bold"),
                    axis.text.x = element_text(margin = margin(t = 15), size = GGPLOTTEXTSIZE * 1.1),
                    legend.spacing.y = unit(0.3, 'cm') ) + 
            geom_hline(yintercept = 0, linewidth = 1, alpha = 0.7) + 
            ylim(c(-1,1))

        ggsave(p, file = file.path("figures", paste0("NAPS-acmeDLNM-", region.choose, "-", response.type, "-max14", "-index.pdf")), width = PLOTWIDTH, height = PLOTHEIGHT)



        
        p.combine <- ggarrange(p, pw1, pf1, ncol=3, nrow=1)
        p.combine <- annotate_figure(p.combine, top = text_grob(paste0("Single-Index ACE-DLNM: ",response.label, "\n"), 
                    color = "black", face = "bold", size = 1.2*GGPLOTSTSIZE))
        ggsave(p.combine, file = file.path("figures", paste0("NAPS-acmeDLNM-", region.choose, "-", response.type, "-main.pdf")), width = 3*PLOTWIDTH, height = 1.1*PLOTHEIGHT)



        ##### other smooth terms from the ACME-DLNM
        ## h(temp)
        pg1 <- ggplot(data = filter(summ$est$smooth, var == "temp"), aes(x = x, y = mode))
        pg1 <- pg1 + geom_line(linewidth = 2, color = "black")
        pg1 <- pg1 + geom_ribbon(aes(x = x, ymax = ul, ymin = ll), alpha = 0.6, fill = "grey")
        pg1 <- pg1 + ylab("Association of Temperature") + xlab("Temperature")
        pg1 <- pg1 + theme(text = element_text(size = GGPLOTTEXTSIZE),
            legend.text=element_text(size=GGPLOTLEGENDSIZE),
            plot.title = element_text(size = 1.2*GGPLOTSTSIZE, face = "bold"),
            plot.subtitle=element_text(size=GGPLOTSTSIZE, face = "bold"),
            legend.spacing.y = unit(0.3, 'cm') )
        #     ylim(c(-0.25, 0.13))
        pg1 <- pg1 + labs(subtitle = "Single-Index ACE-DLNM: h(temp)")
        ggsave(pg1, file = file.path("figures/otherterms/", paste0("NAPS-acmeDLNM-", region.choose, "-", response.type, "-max14", "-htemp.pdf")), width = PLOTWIDTH, height = PLOTHEIGHT)


        ## h(t)
        starting.date <- as.Date("2001-01-01")
        gt_df <- filter(summ$est$smooth, var == "t")
        gt_df$t <- starting.date + gt_df$x
        pg2 <- ggplot(data = gt_df, aes(x = t, y = mode))
        pg2 <- pg2 + geom_line(linewidth = 2, color = "black")
        pg2 <- pg2 + geom_ribbon(aes(x = t, ymax = ul, ymin = ll), alpha = 0.6, fill = "grey")
        pg2 <- pg2 + ylab("Long-Term Trend") + xlab("Time")
        pg2 <- pg2 + theme(text = element_text(size = GGPLOTTEXTSIZE),
            legend.text=element_text(size=GGPLOTLEGENDSIZE),
            plot.title = element_text(size = 1.2*GGPLOTSTSIZE, face = "bold"),
            plot.subtitle=element_text(size=GGPLOTSTSIZE, face = "bold"),
            legend.spacing.y = unit(0.3, 'cm') ) + 
            scale_x_date(date_breaks = "2 years", date_labels = "%Y")
        #     ylim(c(-0.22, 0.3))
        pg2 <- pg2 + labs(subtitle = "Single-Index ACE-DLNM: h(t)")
        ggsave(pg2, file = file.path("figures/otherterms/", paste0("NAPS-acmeDLNM-", region.choose, "-", response.type, "-max14", "-ht.pdf")), width = PLOTWIDTH, height = PLOTHEIGHT)



        ## h(month)
        gt_df <- filter(summ$est$smooth, var == "month")
        pg2 <- ggplot(data = gt_df, aes(x = x, y = mode))
        pg2 <- pg2 + geom_line(linewidth = 2, color = "black")
        pg2 <- pg2 + geom_ribbon(aes(x = x, ymax = ul, ymin = ll), alpha = 0.6, fill = "grey")
        pg2 <- pg2 + ylab("Seasonality") + xlab("Month")
        pg2 <- pg2 + theme(text = element_text(size = GGPLOTTEXTSIZE),
            legend.text=element_text(size=GGPLOTLEGENDSIZE),
            plot.title = element_text(size = 1.2*GGPLOTSTSIZE, face = "bold"),
            plot.subtitle=element_text(size=GGPLOTSTSIZE, face = "bold"),
            legend.spacing.y = unit(0.3, 'cm') )  + 
            scale_x_continuous(breaks=seq(0,12,1))
        #     ylim(c(-0.48, 0.4))
        pg2 <- pg2 + labs(subtitle = "Single-Index ACE-DLNM: h(month)")
        ggsave(pg2, file = file.path("figures/otherterms/", paste0("NAPS-acmeDLNM-", region.choose, "-", response.type, "-max14", "-hmonth.pdf")), width = PLOTWIDTH, height = PLOTHEIGHT)


        ##### residuals
        # source("residuals_new.R")
        # res <- residuals_new(results, plot = FALSE)
        res <- residuals(results, plot = FALSE)
        sum(res$res$rqr > 0)
        sum(res$res$rqr < 0)

        qq_dlnm <- res$p.qq + 
            theme_bw() + 
            theme(text = element_text(size = GGPLOTTEXTSIZE),
                legend.text=element_text(size=GGPLOTLEGENDSIZE),
                plot.title = element_text(size = 1.2*GGPLOTSTSIZE, face = "bold"),
                plot.subtitle=element_text(size=GGPLOTSTSIZE, face = "bold"),
                legend.spacing.y = unit(0.3, 'cm'),
                panel.grid.major = element_blank(), 
                panel.grid.minor = element_blank()) + 
            labs(subtitle = "Single-Index ACE-DLNM: QQ-Plot")
        res_dlnm <- res$p.res + # ylim(-5,5) + 
                theme_bw() + 
                scale_x_continuous(breaks = seq(0, 5477, by = round(5477/30))) +
                theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)) + 
                theme(text = element_text(size = GGPLOTTEXTSIZE),
                        legend.text=element_text(size=GGPLOTLEGENDSIZE),
                        plot.title = element_text(size = 1.2*GGPLOTSTSIZE, face = "bold"),
                        plot.subtitle=element_text(size=GGPLOTSTSIZE, face = "bold"),
                        legend.spacing.y = unit(0.3, 'cm'),
                        panel.grid.major = element_blank(), panel.grid.minor = element_blank()) + 
                labs(subtitle = "Single-Index ACE-DLNM: Residual Plot")
        
        
        p_res <- ggpubr::ggarrange(res_dlnm, qq_dlnm, nrow=1, common.legend = TRUE, legend="right")
        p_res <- annotate_figure(p_res, top = text_grob(paste0("Single-Index ACE-DLNM: ",response.label, "\n"), 
                    color = "black", face = "bold", size = 1.2*GGPLOTSTSIZE))

        ggsave(p_res, file = file.path("figures/otherterms/", paste0("NAPS-acmeDLNM-", region.choose, "-", response.type, "-max14", "-res.pdf")), 
                    width = 2*PLOTWIDTH, height = PLOTHEIGHT)

        object <- results
        for (cd in unique(dat.fit$CD)) {
            cat(cd, "\n")
            CD_name <- CD_dir[cd]
            cd.id <- object$modeldata %>%
                mutate(row_id = row_number()) %>%
                filter(CD == cd) %>%
                pull(row_id)
            data.cd <- filter(object$modeldata, CD == cd)
            y <- data.cd$y
            t <- data.cd$t
            
            # cat(cd, " (y = 0): ", sum(y == 0), "\n")
            # cat(cd, " (y = 1): ", sum(y == 1) / length(y), "\n")

            eta <- object$eta$est

            mu <- exp(eta[cd.id])

            theta <- exp(object$point$log_theta) # theta
            sample.id <- 1:length(y)
            

            set.seed(123)
            rqr <- mapply(function(yi, mui){
                ai <- pnbinom(yi-1, size = theta, mu = mui)
                bi <- pnbinom(yi, size = theta, mu = mui)
                ui <- runif(1, min = ai, max = bi)
                ri <- qnorm(ui)
                return(ri)
            },
            y[sample.id], mu[sample.id])
            
            

            res <- list(res = data.frame(rqr = rqr,
                                        y = y[sample.id],
                                        mu = mu[sample.id],
                                        #    x = x[sample.id],
                                        t = t[sample.id]),
                        p.qq = NULL,
                        p.res = NULL
                        )

            p.qq <- ggplot(data.frame(xx = rqr), aes(sample = xx)) + stat_qq() + stat_qq_line() + xlab("Theoretical quantiles") + ylab("Sample quantiles") + theme_bw()
            res$p.qq <- p.qq
            p.res <- ggplot(data.frame(t = t[sample.id], xx = rqr), aes(x = t, y = xx)) +
                geom_point() + geom_hline(yintercept = 0) +
                scale_x_continuous(breaks = seq(min(res$res$t), max(res$res$t), by = round((max(res$res$t) - min(res$res$t))/50))) +
                xlab("Time") + ylab("Randomized Quantile Residuals") + theme_bw() +
                theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))
            res$p.res <- p.res

            # res$res %>% filter(abs(rqr) > 2.5) %>% mutate(date = t + starting.date) %>% select(date) %>% arrange(date)

            qq_dlnm <- res$p.qq + 
                theme_bw() + 
                theme(text = element_text(size = GGPLOTTEXTSIZE),
                    legend.text=element_text(size=GGPLOTLEGENDSIZE),
                    plot.title = element_text(size = 1.2*GGPLOTSTSIZE, face = "bold"),
                    plot.subtitle=element_text(size=GGPLOTSTSIZE, face = "bold"),
                    legend.spacing.y = unit(0.3, 'cm'),
                    panel.grid.major = element_blank(), 
                    panel.grid.minor = element_blank()) + 
                labs(subtitle = "Single-Index ACE-DLNM: QQ-Plot")
            res_dlnm <- res$p.res + # ylim(-5,5) + 
                    theme_bw() + 
                    scale_x_continuous(breaks = seq(0, 5477, by = round(5477/30))) +
                    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)) + 
                    theme(text = element_text(size = GGPLOTTEXTSIZE),
                            legend.text=element_text(size=GGPLOTLEGENDSIZE),
                            plot.title = element_text(size = 1.2*GGPLOTSTSIZE, face = "bold"),
                            plot.subtitle=element_text(size=GGPLOTSTSIZE, face = "bold"),
                            legend.spacing.y = unit(0.3, 'cm'),
                            panel.grid.major = element_blank(), panel.grid.minor = element_blank()) + 
                    labs(subtitle = "Single-Index ACE-DLNM: Residual Plot")

        
            p_acf <- autoplot(acf(res$res$rqr, plot = FALSE)) +
                labs(
                    title = "Autocorrelation Function",
                    x = "Lag",
                    y = "ACF"
                ) + 
                theme(text = element_text(size = GGPLOTTEXTSIZE),
                            legend.text=element_text(size=GGPLOTLEGENDSIZE),
                            plot.title = element_text(size = 1.05*GGPLOTSTSIZE, face = "bold"),
                            plot.subtitle=element_text(size=GGPLOTSTSIZE, face = "bold"),
                            legend.spacing.y = unit(0.3, 'cm'),
                            panel.grid.major = element_blank(), panel.grid.minor = element_blank())

            p_res <- ggpubr::ggarrange(res_dlnm, qq_dlnm, p_acf, nrow=1, common.legend = TRUE, legend="right")
            p_res <- annotate_figure(p_res, top = text_grob(paste0("Single-Index ACE-DLNM: ",response.label, " (", CD_name, ")\n"), 
                    color = "black", face = "bold", size = 1.2*GGPLOTSTSIZE))

            ggsave(p_res, file = file.path("figures/otherterms/", paste0("NAPS-acmeDLNM-", region.choose, "-", response.type, "-max14-", cd,"-res.pdf")), 
                width = 3*PLOTWIDTH, height = PLOTHEIGHT)
        }    
        

    } 

    ######## SID-DLNM #############
    modelname <- file.path("results", paste0("NAPS_sidDLNM_maxL14_",region.choose, "_", response.type, "_", exposure.choose, ".RData"))
    if(file.exists(modelname)) {
        cat("Load model data")
        load(modelname)

        dat.fit.draw <- filter(dat.fit, date <= "2015-12-31")
        min <- sum(results$point$index * c(-PM25.mean/PM25.sd, -O3.mean/O3.sd, -NO2.mean/NO2.sd))
        Q1 <- sum(results$point$index * c(quantile(dat.fit.draw$PM25.std, 0.25), quantile(dat.fit.draw$O3.std, 0.25), quantile(dat.fit.draw$NO2.std, 0.25)))
        Q2 <- sum(results$point$index * c(quantile(dat.fit.draw$PM25.std, 0.5), quantile(dat.fit.draw$O3.std, 0.5), quantile(dat.fit.draw$NO2.std, 0.5)))
        Q3 <- sum(results$point$index * c(quantile(dat.fit.draw$PM25.std, 0.75), quantile(dat.fit.draw$O3.std, 0.75), quantile(dat.fit.draw$NO2.std, 0.75)))



        B_inner_sum <- Reduce("+", mapply("*", results$data$B_inner, results$point$index, SIMPLIFY = FALSE))
        E.mode.quantile <- quantile(B_inner_sum, c(0.0025, 0.9975))
        E.eval <- seq(E.mode.quantile[1], E.mode.quantile[2], length.out = 100)
        E.eval <- c(Q1, Q2, Q3, E.eval)
        E.eval <- sort(E.eval)


        summ <- summary(results, E.eval = E.eval, cen = Q1)


        switch(response.type,
                "mort_all_count" = {response.label <- "All-Cause Mortality"},
                "mort_cir_count" = {response.label <- "Circulatory Mortality"},
                "mort_Pulm_count" = {response.label <- "Respiratory Mortality"}, 
                "morb_all_count" = {response.label <- "All-Cause Hospitalization"},
                "morb_cir_count" = {response.label <- "Circulatory Hospitalization"},
                "morb_Pulm_count" = {response.label <- "Respiratory Hospitalization"}
        )


        surface.df <- summ$est$surface
        surface.df <- surface.df %>%
            filter(E %in% seq(E.mode.quantile[1], E.mode.quantile[2], length.out = 100)) %>%
            filter(l %in% seq(0, 14, by = 1))
        ylimu <- max(surface.df$ul)
        yliml <- min(surface.df$ll)

        pdf(file = file.path("figures", paste0("NAPS-sidDLNM-",region.choose, "-", response.type, "-surface.pdf")),
            width = 6, height = 5)
        par(mar = c(2, 2, 2, 2))

        persp(seq(E.mode.quantile[1], E.mode.quantile[2], length.out = 100), seq(0, 14, by = 1), 
            matrix(surface.df$mode, nrow = 100, ncol = 15),
            xlab = "Index", ylab = "Lag", zlab = "", 
            main = paste0("Single-Index DLNM: ", response.label, "\n Point Estimate"),
            phi=25,cex.axis=0.7,cex.lab=0.8,nticks=9,
            col = "lightblue",
            cex.main = 0.8,
            ticktype = "detailed",
            zlim = c(yliml, ylimu),
            theta=230)
        dev.off()



        pdf(file = file.path("figures", paste0("NAPS-sidDLNM-",region.choose, "-", response.type, "-surface-ul.pdf")),
            width = 6, height = 5)
        par(mar = c(2, 2, 2, 2))

        persp(seq(E.mode.quantile[1], E.mode.quantile[2], length.out = 100), seq(0, 14, by = 1), 
            matrix(surface.df$ul, nrow = 100, ncol = 15),
            xlab = "Index", ylab = "Lag", zlab = "", 
            main = paste0("Single-Index DRF-DLNM: ", response.label, "\n Upper 95% CI"),
            phi=25,cex.axis=0.7,cex.lab=0.8,nticks=9,
            col = "lightblue",
            cex.main = 0.8,
            ticktype = "detailed",
            zlim = c(yliml, ylimu),
            theta=230)
        dev.off()


        pdf(file = file.path("figures", paste0("NAPS-sidDLNM-",region.choose, "-", response.type, "-surface-ll.pdf")),
            width = 6, height = 5)
        par(mar = c(2, 2, 2, 2))

        persp(seq(E.mode.quantile[1], E.mode.quantile[2], length.out = 100), seq(0, 14, by = 1), 
            matrix(surface.df$ll, nrow = 100, ncol = 15),
            xlab = "Index", ylab = "Lag", zlab = "", 
            main = paste0("Single-Index DRF-DLNM: ", response.label, "\n Lower 95% CI"),
            phi=25,cex.axis=0.7,cex.lab=0.8,nticks=9,
            col = "lightblue",
            cex.main = 0.8,
            ticktype = "detailed",
            zlim = c(yliml, ylimu),
            theta=230)
        dev.off()




        ## draw figures

        lag.draw1 <- filter(summ$est$surface, summ$est$surface$E == Q2)

        lag.draw2 <- filter(summ$est$surface, summ$est$surface$E == Q3)




        E.draw1 <- filter(summ$est$surface, summ$est$surface$l == 0)

        E.draw2 <- filter(summ$est$surface, summ$est$surface$l == 3)

        E.draw3 <- filter(summ$est$surface, summ$est$surface$l == 14)

        ylimul <- max(lag.draw2$ul, lag.draw1$ul, E.draw1$ul, E.draw2$ul, E.draw3$ul)
        ylimll <- min(lag.draw2$ll, lag.draw1$ll, E.draw1$ll, E.draw2$ll, E.draw3$ll)



        pw1.sid <- ggplot(data = lag.draw1, aes(x = l, y = mode))
        pw1.sid <- pw1.sid + #geom_line(aes(x = l, y = ul), linetype = "dashed", linewidth = 1.5, alpha = 0.7, color = "#2c7bb6") + 
            #geom_line(aes(x = l, y = ll), linetype = "dashed", linewidth = 1.5, alpha = 0.7, color = "#2c7bb6")
            geom_ribbon(aes(x = l, ymax = ul, ymin = ll), alpha = 0.6, fill = "grey")
        pw1.sid <- pw1.sid + geom_line(linewidth = 2, color = "black")
        pw1.sid <- pw1.sid + xlab("Lag") + ylab(expression(psi))
        pw1.sid <- pw1.sid + theme(text = element_text(size = GGPLOTTEXTSIZE),
            legend.text=element_text(size=GGPLOTLEGENDSIZE),
            plot.title = element_text(size = GGPLOTSTSIZE, face = "bold"),
            plot.subtitle=element_text(size=GGPLOTSTSIZE, face = "bold"),
            legend.spacing.y = unit(0.3, 'cm') )
            # ylim(c(-1,1.1))
        pw1.sid <- pw1.sid + 
            scale_x_continuous(breaks=seq(0,results$data$maxL,1))
        # pw1.sid <- pw1.sid + labs(subtitle = paste0("Single Index DRF-DLNM \nExposure Levels at the 25% Quantile; Index = ", round(Q1,1)), #: PM2.5, O3, NO2
        #                        title = response.label)
        pw1.sid <- pw1.sid + labs(subtitle = paste0("Exposure Levels at 50% Quantile\nIndex = ", round(Q2,1)))
        pw1.sid <- pw1.sid + ylim(c(ylimll, ylimul)) + 
            scale_y_continuous(
                    limits = c(ylimll, ylimul)
                    # breaks = seq(ylimll, ylimul, by = 0.01),
                    # labels = scales::number_format(accuracy = 0.01)
                ) # + geom_hline(yintercept = 0, linewidth = 1, alpha = 0.7) 

        ggsave(pw1.sid, file = file.path("figures", paste0("NAPS-sidDLNM-",region.choose, "-", response.type, "-lag-Q2.pdf")), width = PLOTWIDTH, height = PLOTHEIGHT)

        pw2.sid <- ggplot(data = lag.draw2, aes(x = l, y = mode))
        pw2.sid <- pw2.sid + #geom_line(aes(x = l, y = ul), linetype = "dashed", linewidth = 1.5, alpha = 0.7, color = "#2c7bb6") + 
            #geom_line(aes(x = l, y = ll), linetype = "dashed", linewidth = 1.5, alpha = 0.7, color = "#2c7bb6")
            geom_ribbon(aes(x = l, ymax = ul, ymin = ll), alpha = 0.6, fill = "grey")
        pw2.sid <- pw2.sid + geom_line(linewidth = 2, color = "black")
        pw2.sid <- pw2.sid + xlab("Lag") + ylab(expression(psi))
        pw2.sid <- pw2.sid + theme(text = element_text(size = GGPLOTTEXTSIZE),
            legend.text=element_text(size=GGPLOTLEGENDSIZE),
            plot.title = element_text(size = GGPLOTSTSIZE, face = "bold"),
            plot.subtitle=element_text(size=GGPLOTSTSIZE, face = "bold"),
            legend.spacing.y = unit(0.3, 'cm') )
            # ylim(c(-1,1.1))
        pw2.sid <- pw2.sid + 
            scale_x_continuous(breaks=seq(0,results$data$maxL,1))
        # pw2.sid <- pw2.sid + labs(subtitle = paste0("Single Index DRF-DLNM \nExposure Levels at the 75% Quantile; Index = ", round(Q3,1)), #: PM2.5, O3, NO2
        #                        title = response.label)
        pw2.sid <- pw2.sid + labs(subtitle = paste0("Exposure Levels at 75% Quantile\nIndex = ", round(Q3,1)))
        pw2.sid <- pw2.sid + ylim(c(ylimll, ylimul)) + 
            scale_y_continuous(
                    limits = c(ylimll, ylimul)
                    # breaks = seq(ylimll, ylimul, by = 0.01)
                    # labels = scales::number_format(accuracy = 0.01)
                ) # + geom_hline(yintercept = 0, linewidth = 1, alpha = 0.7) 

        ggsave(pw2.sid, file = file.path("figures", paste0("NAPS-sidDLNM-",region.choose, "-", response.type, "-lag-Q3.pdf")), width = PLOTWIDTH, height = PLOTHEIGHT)


        pf1.sid <- ggplot(data = E.draw1, aes(x = E, y = mode))
        pf1.sid <- pf1.sid + geom_ribbon(aes(ymax = ul, ymin = ll), alpha = 0.6, fill = "grey")
        pf1.sid <- pf1.sid + geom_line(linewidth = 2, color = "black")
        pf1.sid <- pf1.sid + ylab(expression(psi)) + xlab("Index")
        pf1.sid <- pf1.sid + theme(text = element_text(size = GGPLOTTEXTSIZE),
            legend.text=element_text(size=GGPLOTLEGENDSIZE),
            plot.title = element_text(size = GGPLOTSTSIZE, face = "bold"),
            plot.subtitle=element_text(size=GGPLOTSTSIZE, face = "bold"),
            legend.spacing.y = unit(0.3, 'cm') ) + 
            geom_hline(yintercept = 0, linewidth = 1, alpha = 0.7) 

            # ylim(c(-0.06, 0.03))
            # xlim(c(x.ll, x.ul))

        # pf1 <- pf1 + labs(subtitle = paste0("Single Index DRF-DLNM \nLag 0"),
        #                        title = response.label)
        pf1.sid <- pf1.sid + labs(subtitle = paste0("Lag = 0"))
        pf1.sid <- pf1.sid + ylim(c(ylimll, ylimul))
        ggsave(pf1.sid, file = file.path("figures", paste0("NAPS-sidDLNM-",region.choose, "-", response.type, "-E-lag0.pdf")), width = PLOTWIDTH, height = PLOTHEIGHT)


        pf2.sid <- ggplot(data = E.draw2, aes(x = E, y = mode))
        pf2.sid <- pf2.sid + geom_ribbon(aes(ymax = ul, ymin = ll), alpha = 0.6, fill = "grey")
        pf2.sid <- pf2.sid + geom_line(linewidth = 2, color = "black")
        pf2.sid <- pf2.sid + ylab(expression(psi)) + xlab("Index")
        pf2.sid <- pf2.sid + theme(text = element_text(size = GGPLOTTEXTSIZE),
            legend.text=element_text(size=GGPLOTLEGENDSIZE),
            plot.title = element_text(size = GGPLOTSTSIZE, face = "bold"),
            plot.subtitle=element_text(size=GGPLOTSTSIZE, face = "bold"),
            legend.spacing.y = unit(0.3, 'cm') ) + 
            geom_hline(yintercept = 0, linewidth = 1, alpha = 0.7) 

        # pf2 <- pf2 + labs(subtitle = paste0("Single Index DRF-DLNM \nLag 3"),
        #                        title = response.label)
        pf2.sid <- pf2.sid + labs(subtitle = paste0("Lag = 3"))
        pf2.sid <- pf2.sid + ylim(c(ylimll, ylimul))
        ggsave(pf2.sid, file = file.path("figures", paste0("NAPS-sidDLNM-",region.choose, "-", response.type, "-E-lag3.pdf")), width = PLOTWIDTH, height = PLOTHEIGHT)



        pf3.sid <- ggplot(data = E.draw3, aes(x = E, y = mode))
        pf3.sid <- pf3.sid + geom_ribbon(aes(ymax = ul, ymin = ll), alpha = 0.6, fill = "grey")
        pf3.sid <- pf3.sid + geom_line(linewidth = 2, color = "black")
        pf3.sid <- pf3.sid + ylab(expression(psi)) + xlab("Index")
        pf3.sid <- pf3.sid + theme(text = element_text(size = GGPLOTTEXTSIZE),
            legend.text=element_text(size=GGPLOTLEGENDSIZE),
            plot.title = element_text(size = GGPLOTSTSIZE, face = "bold"),
            plot.subtitle=element_text(size=GGPLOTSTSIZE, face = "bold"),
            legend.spacing.y = unit(0.3, 'cm') ) + 
            geom_hline(yintercept = 0, linewidth = 1, alpha = 0.7) 

        # pf3 <- pf3 + labs(subtitle = paste0("Single Index DRF-DLNM \nLag 14"),
        #                        title = response.label)
        pf3.sid <- pf3.sid + labs(subtitle = paste0("Lag = 14"))
        pf3.sid <- pf3.sid + ylim(c(ylimll, ylimul))
        ggsave(pf3.sid, file = file.path("figures", paste0("NAPS-sidDLNM-",region.choose, "-", response.type, "-E-lag14.pdf")), width = PLOTWIDTH, height = PLOTHEIGHT)



        point <- results$point$index
        CI <- apply(results$CI.sample$index_sample, 2, function(col.) quantile(col., c(0.025, 0.975)))


        df.sid <- data.frame(
            x = factor(c("PM25", "O3", "NO2"), levels = c("PM25", "O3", "NO2")),
            estimate = point,
            lower = CI[1, ],
            upper = CI[2, ]
        )

        p.sid <- ggplot(df.sid, aes(x = x, y = estimate)) +
            geom_point(size = 8) +
            geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.2, linewidth = 2) +
            labs(x = NULL, y = "Index Weight", subtitle = "\nIndex Weight") +
            theme(text = element_text(size = GGPLOTTEXTSIZE),
                    legend.text=element_text(size=GGPLOTLEGENDSIZE),
                    plot.title = element_text(size = GGPLOTSTSIZE, face = "bold"),
                    plot.subtitle=element_text(size=GGPLOTSTSIZE, face = "bold"),
                    axis.text.x = element_text(margin = margin(t = 15), size = GGPLOTTEXTSIZE * 1.1),
                    legend.spacing.y = unit(0.3, 'cm') ) + 
            geom_hline(yintercept = 0, linewidth = 1, alpha = 0.7) + 
            ylim(c(-1, 1))

        ggsave(p.sid, file = file.path("figures", paste0("NAPS-sidDLNM-", region.choose, "-", response.type, "-index.pdf")), width = PLOTWIDTH, height = PLOTHEIGHT)

        
        p.combine <- ggarrange(p.sid, pw1.sid, pw2.sid, pf1.sid, pf2.sid, pf3.sid, ncol=3, nrow=2)
        p.combine <- annotate_figure(p.combine, top = text_grob(paste0("Single-Index DRF-DLNM: ",response.label, "\n"), 
                    color = "black", face = "bold", size = 1.2*GGPLOTSTSIZE))
        ggsave(p.combine, file = file.path("figures", paste0("NAPS-sidDLNM-", region.choose, "-", response.type, "-main.pdf")), width = 3*PLOTWIDTH, height = 2.1*PLOTHEIGHT)



        ##### other smooth terms from the sidDLNM
        ## h(temp)
        pg1 <- ggplot(data = filter(summ$est$smooth, var == "temp"), aes(x = x, y = mode))
        pg1 <- pg1 + geom_line(linewidth = 2, color = "black")
        pg1 <- pg1 + geom_ribbon(aes(x = x, ymax = ul, ymin = ll), alpha = 0.6, fill = "grey")
        pg1 <- pg1 + ylab("Association of Temperature") + xlab("Temperature")
        pg1 <- pg1 + theme(text = element_text(size = GGPLOTTEXTSIZE),
            legend.text=element_text(size=GGPLOTLEGENDSIZE),
            plot.title = element_text(size = 1.2*GGPLOTSTSIZE, face = "bold"),
            plot.subtitle=element_text(size=GGPLOTSTSIZE, face = "bold"),
            legend.spacing.y = unit(0.3, 'cm') )
        #     ylim(c(-0.25, 0.13))
        pg1 <- pg1 + labs(subtitle = "Single-Index DRF-DLNM: h(temp)")
        ggsave(pg1, file = file.path("figures/otherterms/", paste0("NAPS-sidDLNM-", region.choose, "-", response.type, "-max14", "-htemp.pdf")), width = PLOTWIDTH, height = PLOTHEIGHT)


        ## h(t)
        starting.date <- as.Date("2001-01-01")
        gt_df <- filter(summ$est$smooth, var == "t")
        gt_df$t <- starting.date + gt_df$x
        pg2 <- ggplot(data = gt_df, aes(x = t, y = mode))
        pg2 <- pg2 + geom_line(linewidth = 2, color = "black")
        pg2 <- pg2 + geom_ribbon(aes(x = t, ymax = ul, ymin = ll), alpha = 0.6, fill = "grey")
        pg2 <- pg2 + ylab("Long-Term Trend") + xlab("Time")
        pg2 <- pg2 + theme(text = element_text(size = GGPLOTTEXTSIZE),
            legend.text=element_text(size=GGPLOTLEGENDSIZE),
            plot.title = element_text(size = 1.2*GGPLOTSTSIZE, face = "bold"),
            plot.subtitle=element_text(size=GGPLOTSTSIZE, face = "bold"),
            legend.spacing.y = unit(0.3, 'cm') ) + 
            scale_x_date(date_breaks = "2 years", date_labels = "%Y")
        #     ylim(c(-0.22, 0.3))
        pg2 <- pg2 + labs(subtitle = "Single-Index DRF-DLNM: h(t)")
        ggsave(pg2, file = file.path("figures/otherterms/", paste0("NAPS-sidDLNM-", region.choose, "-", response.type, "-max14", "-ht.pdf")), width = PLOTWIDTH, height = PLOTHEIGHT)



        ## h(month)
        gt_df <- filter(summ$est$smooth, var == "month")
        pg2 <- ggplot(data = gt_df, aes(x = x, y = mode))
        pg2 <- pg2 + geom_line(linewidth = 2, color = "black")
        pg2 <- pg2 + geom_ribbon(aes(x = x, ymax = ul, ymin = ll), alpha = 0.6, fill = "grey")
        pg2 <- pg2 + ylab("Seasonality") + xlab("Month")
        pg2 <- pg2 + theme(text = element_text(size = GGPLOTTEXTSIZE),
            legend.text=element_text(size=GGPLOTLEGENDSIZE),
            plot.title = element_text(size = 1.2*GGPLOTSTSIZE, face = "bold"),
            plot.subtitle=element_text(size=GGPLOTSTSIZE, face = "bold"),
            legend.spacing.y = unit(0.3, 'cm') )  + 
            scale_x_continuous(breaks=seq(0,12,1))
        #     ylim(c(-0.48, 0.4))
        pg2 <- pg2 + labs(subtitle = "Single-Index DRF-DLNM: h(month)")
        ggsave(pg2, file = file.path("figures/otherterms/", paste0("NAPS-sidDLNM-", region.choose, "-", response.type, "-max14", "-hmonth.pdf")), width = PLOTWIDTH, height = PLOTHEIGHT)





        ##### residuals
        # source("residuals_new.R")
        if(dim(results$CI.sample$eta_sample_mat)[1] == 0) {
            etaname_sid <- file.path("summary", paste0("NAPS_sidDLNM_maxL14_",region.choose, "_", response.type, "_", exposure.choose, "_eta.RData"))
            load(etaname_sid)
            results$eta$est <- eta.sidDLNM$eta$est
        }
        
        res <- residuals(results, plot = FALSE)
        # res$res %>% filter(abs(rqr) > 2.5) %>% mutate(date = t + starting.date) %>% select(date) %>% arrange(date)

        qq_dlnm <- res$p.qq + 
            theme_bw() + 
            theme(text = element_text(size = GGPLOTTEXTSIZE),
                legend.text=element_text(size=GGPLOTLEGENDSIZE),
                plot.title = element_text(size = 1.2*GGPLOTSTSIZE, face = "bold"),
                plot.subtitle=element_text(size=GGPLOTSTSIZE, face = "bold"),
                legend.spacing.y = unit(0.3, 'cm'),
                panel.grid.major = element_blank(), 
                panel.grid.minor = element_blank()) + 
            labs(subtitle = "Single-Index DRF-DLNM: QQ-Plot")
        res_dlnm <- res$p.res + # ylim(-5,5) + 
                theme_bw() + 
                scale_x_continuous(breaks = seq(0, 5477, by = round(5477/30))) +
                theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)) + 
                theme(text = element_text(size = GGPLOTTEXTSIZE),
                        legend.text=element_text(size=GGPLOTLEGENDSIZE),
                        plot.title = element_text(size = 1.2*GGPLOTSTSIZE, face = "bold"),
                        plot.subtitle=element_text(size=GGPLOTSTSIZE, face = "bold"),
                        legend.spacing.y = unit(0.3, 'cm'),
                        panel.grid.major = element_blank(), panel.grid.minor = element_blank()) + 
                labs(subtitle = "Single-Index DRF-DLNM: Residual Plot")
        

        p_res <- ggpubr::ggarrange(res_dlnm, qq_dlnm, nrow=1, common.legend = TRUE, legend="right")
        p_res <- annotate_figure(p_res, top = text_grob(paste0("Single-Index DRF-DLNM: ",response.label, "\n"), 
                    color = "black", face = "bold", size = 1.2*GGPLOTSTSIZE))

        ggsave(p_res, file = file.path("figures/otherterms/", paste0("NAPS-sidDLNM-", region.choose, "-", response.type, "-max14", "-res.pdf")), width = 2*PLOTWIDTH, height = PLOTHEIGHT)



        object <- results
        for (cd in unique(dat.fit$CD)) {
            cat(cd, "\n")
            CD_name <- CD_dir[cd]
            cd.id <- object$modeldata %>%
                mutate(row_id = row_number()) %>%
                filter(CD == cd) %>%
                pull(row_id)
            data.cd <- filter(object$modeldata, CD == cd)
            y <- data.cd$y
            t <- data.cd$t
            eta <- object$eta$est

            mu <- exp(eta[cd.id])

            theta <- exp(object$point$log_theta) # theta
            sample.id <- 1:length(y)
            

            set.seed(123)
            rqr <- mapply(function(yi, mui){
                ai <- pnbinom(yi-1, size = theta, mu = mui)
                bi <- pnbinom(yi, size = theta, mu = mui)
                ui <- runif(1, min = ai, max = bi)
                ri <- qnorm(ui)
                return(ri)
            },
            y[sample.id], mu[sample.id])
            
            

            res <- list(res = data.frame(rqr = rqr,
                                        y = y[sample.id],
                                        mu = mu[sample.id],
                                        #    x = x[sample.id],
                                        t = t[sample.id]),
                        p.qq = NULL,
                        p.res = NULL
                        )

            p.qq <- ggplot(data.frame(xx = rqr), aes(sample = xx)) + stat_qq() + stat_qq_line() + xlab("Theoretical quantiles") + ylab("Sample quantiles") + theme_bw()
            res$p.qq <- p.qq
            p.res <- ggplot(data.frame(t = t[sample.id], xx = rqr), aes(x = t, y = xx)) +
                geom_point() + geom_hline(yintercept = 0) +
                scale_x_continuous(breaks = seq(min(res$res$t), max(res$res$t), by = round((max(res$res$t) - min(res$res$t))/50))) +
                xlab("Time") + ylab("Randomized Quantile Residuals") + theme_bw() +
                theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))
            res$p.res <- p.res

            # res$res %>% filter(abs(rqr) > 2.5) %>% mutate(date = t + starting.date) %>% select(date) %>% arrange(date)

            qq_dlnm <- res$p.qq + 
                theme_bw() + 
                theme(text = element_text(size = GGPLOTTEXTSIZE),
                    legend.text=element_text(size=GGPLOTLEGENDSIZE),
                    plot.title = element_text(size = 1.2*GGPLOTSTSIZE, face = "bold"),
                    plot.subtitle=element_text(size=GGPLOTSTSIZE, face = "bold"),
                    legend.spacing.y = unit(0.3, 'cm'),
                    panel.grid.major = element_blank(), 
                    panel.grid.minor = element_blank()) + 
                labs(subtitle = "Single-Index DRF-DLNM: QQ-Plot")
            res_dlnm <- res$p.res + # ylim(-5,5) + 
                    theme_bw() + 
                    scale_x_continuous(breaks = seq(0, 5477, by = round(5477/30))) +
                    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)) + 
                    theme(text = element_text(size = GGPLOTTEXTSIZE),
                            legend.text=element_text(size=GGPLOTLEGENDSIZE),
                            plot.title = element_text(size = 1.2*GGPLOTSTSIZE, face = "bold"),
                            plot.subtitle=element_text(size=GGPLOTSTSIZE, face = "bold"),
                            legend.spacing.y = unit(0.3, 'cm'),
                            panel.grid.major = element_blank(), panel.grid.minor = element_blank()) + 
                    labs(subtitle = "Single-Index DRF-DLNM: Residual Plot")
            p_acf <- autoplot(acf(res$res$rqr, plot = FALSE)) +
                labs(
                    title = "Autocorrelation Function",
                    x = "Lag",
                    y = "ACF"
                ) + 
                theme(text = element_text(size = GGPLOTTEXTSIZE),
                            legend.text=element_text(size=GGPLOTLEGENDSIZE),
                            plot.title = element_text(size = 1.05*GGPLOTSTSIZE, face = "bold"),
                            plot.subtitle=element_text(size=GGPLOTSTSIZE, face = "bold"),
                            legend.spacing.y = unit(0.3, 'cm'),
                            panel.grid.major = element_blank(), panel.grid.minor = element_blank())


            p_res <- ggpubr::ggarrange(res_dlnm, qq_dlnm, p_acf, nrow=1, common.legend = TRUE, legend="right")
            p_res <- annotate_figure(p_res, top = text_grob(paste0("Single-Index DRF-DLNM: ",response.label, " (", CD_name, ")\n"), 
                    color = "black", face = "bold", size = 1.2*GGPLOTSTSIZE))

            ggsave(p_res, file = file.path("figures/otherterms/", paste0("NAPS-sidDLNM-", region.choose, "-", response.type, "-max14-", cd,"-res.pdf")), width = 3*PLOTWIDTH, height = PLOTHEIGHT)
        }    

    }


    
    
    ###### Additive ACE-DLNM #####################
    modelname_aceDLNMadditive <- file.path("results", paste0("NAPS_aceDLNMadditive_maxL14_",region.choose, "_", response.type, "_", exposure.choose, ".RData"))
    cat("Load model data")
    load(modelname_aceDLNMadditive)

    
    Q1 <- c(quantile(dat.fit$PM25, 0.25), quantile(dat.fit$O3, 0.25), quantile(dat.fit$NO2, 0.25))
    Q3 <- c(quantile(dat.fit$PM25, 0.75), quantile(dat.fit$O3, 0.75), quantile(dat.fit$NO2, 0.75))


    wl1.fit <- function(lnew) c(1, aceDLNMadditive:::Bsplinevec2Con(lnew, results$data$knots_w, 4, results$data$Zw %*% results$data$Uwpen)) %*% results$point$alpha_w[[1]]
    wl1.fit <- Vectorize(wl1.fit)
    wl1.sum <- integrate(wl1.fit, lower = 0, upper = 14)$value 
    E1.Q1 <- wl1.sum*Q1[1]

    wl2.fit <- function(lnew) c(1, aceDLNMadditive:::Bsplinevec2Con(lnew, results$data$knots_w, 4, results$data$Zw %*% results$data$Uwpen)) %*% results$point$alpha_w[[2]]
    wl2.fit <- Vectorize(wl2.fit)
    wl2.sum <- integrate(wl2.fit, lower = 0, upper = 14)$value 
    E2.Q1 <- wl2.sum*Q1[2]

    wl3.fit <- function(lnew) c(1, aceDLNMadditive:::Bsplinevec2Con(lnew, results$data$knots_w, 4, results$data$Zw %*% results$data$Uwpen)) %*% results$point$alpha_w[[3]]
    wl3.fit <- Vectorize(wl3.fit)
    wl3.sum <- integrate(wl3.fit, lower = 0, upper = 14)$value 
    E3.Q1 <- wl3.sum*Q1[3]


    summ <- summary(results, plot = FALSE, E0 = c(E1.Q1, E2.Q1, E3.Q1))

    pw.list <- list()
    pf.list <- list()
    for (x.name in c("x1","x2","x3")) {
        exposure.name <- switch(x.name,
                                "x1" = "PM2.5",
                                "x2" = "O3",
                                "x3" = "NO2")
        pw1 <- ggplot(data = summ[[x.name]]$est$wl, aes(x = l, y = mode))
        pw1 <- pw1 + geom_ribbon(aes(x = l, ymax = ul, ymin = ll), alpha = 0.6, fill = "grey")
        pw1 <- pw1 + geom_line(linewidth = 2, color = "black")
        pw1 <- pw1 + xlab("Lag") + ylab("Weight")
        pw1 <- pw1 + theme(text = element_text(size = GGPLOTTEXTSIZE),
            legend.text=element_text(size=GGPLOTLEGENDSIZE),
            plot.title = element_text(size = 1.2*GGPLOTSTSIZE, face = "bold"),
            plot.subtitle=element_text(size=GGPLOTSTSIZE),
            legend.spacing.y = unit(0.3, 'cm') )
            # ylim(c(-1,1.1))
        pw1 <- pw1 + geom_hline(yintercept = 0, linewidth = 1, alpha = 0.7) + 
            scale_x_continuous(breaks=seq(0,results$data$maxL,1))
        pw1 <- pw1 + labs(subtitle = paste0("Lag Weight w: ", exposure.name))
        pw.list[[x.name]] <- pw1
        ggsave(pw1, file = file.path("figures", paste0("NAPS-aceDLNMadditive-",exposure.name,"-", region.choose, "-", response.type, "-max14", "-w.pdf")), width = PLOTWIDTH, height = PLOTHEIGHT)

        draw.fE <- summ[[x.name]]$est$fE0
        pf1 <- ggplot(data = draw.fE, aes(x = E, y = mode))
        pf1 <- pf1 + geom_line(linewidth = 2, color = "black")
        pf1 <- pf1 + geom_ribbon(aes(ymax = ul, ymin = ll), alpha = 0.6, fill = "grey")
        pf1 <- pf1 + ylab("ACERF") + xlab("Adaptive Cumulative Exposure")
        pf1 <- pf1 + theme(text = element_text(size = GGPLOTTEXTSIZE),
            legend.text=element_text(size=GGPLOTLEGENDSIZE),
            plot.title = element_text(size = 1.2*GGPLOTSTSIZE, face = "bold"),
            plot.subtitle=element_text(size=GGPLOTSTSIZE),
            legend.spacing.y = unit(0.3, 'cm') ) + 
            geom_hline(yintercept = 0, linewidth = 1, alpha = 0.7) 
            # ylim(c(-0.06, 0.03))
            # xlim(c(x.ll, x.ul))
        pf1 <- pf1 + labs(subtitle = paste0("ACERF: ", exposure.name))
        pf.list[[x.name]] <- pf1
        # ggsave(pf1, file = file.path("figures", paste0("aceDLNMadditive-",exposure.name,"-", region.choose, "-", response.type, "-max14", "-f.pdf")), width = PLOTWIDTH, height = PLOTHEIGHT)
        ggsave(pf1, file = file.path("figures", paste0("NAPS-aceDLNMadditive-",exposure.name,"-", region.choose, "-", response.type, "-max14", "-f.pdf")), width = PLOTWIDTH, height = PLOTHEIGHT)



    }

    # make the same ylim for the three fE plots
    ylimll <- min(sapply(pf.list, function(pf) ggplot_build(pf)$layout$panel_scales_y[[1]]$range$range[1]))
    ylimul <- max(sapply(pf.list, function(pf) ggplot_build(pf)$layout$panel_scales_y[[1]]$range$range[2]))
    pf.list <- lapply(pf.list, function(pf) pf + ylim(c(ylimll, ylimul)))
    # make the same ylim for the three w(l) plots
    wylimll <- min(sapply(pw.list, function(pw) ggplot_build(pw)$layout$panel_scales_y[[1]]$range$range[1]))
    wylimul <- max(sapply(pw.list, function(pw) ggplot_build(pw)$layout$panel_scales_y[[1]]$range$range[2]))
    pw.list <- lapply(pw.list, function(pw) pw + ylim(c(wylimll, wylimul)))
    p.combine <- ggarrange(pw.list[[1]], pw.list[[2]], pw.list[[3]], pf.list[[1]], pf.list[[2]], pf.list[[3]], ncol=3, nrow=2)
    p.combine <- annotate_figure(p.combine, top = text_grob(paste0("Additive ACE-DLNM: ",response.label, "\n"), 
                color = "black", face = "bold", size = 1.2*GGPLOTSTSIZE))
    ggsave(p.combine, file = file.path("figures", paste0("NAPS-aceDLNMadditive-", region.choose, "-", response.type, "-main.pdf")), width = 3*PLOTWIDTH, height = 2.2*PLOTHEIGHT)




    ##### other smooth terms from the additive ACE-DLNM
    ## h(temp)
    pg1 <- ggplot(data = filter(summ$smooth$est$smooth, var == "temp"), aes(x = x, y = mode))
    pg1 <- pg1 + geom_line(linewidth = 2, color = "black")
    pg1 <- pg1 + geom_ribbon(aes(x = x, ymax = ul, ymin = ll), alpha = 0.6, fill = "grey")
    pg1 <- pg1 + ylab("Association of Temperature") + xlab("Temperature")
    pg1 <- pg1 + theme(text = element_text(size = GGPLOTTEXTSIZE),
        legend.text=element_text(size=GGPLOTLEGENDSIZE),
        plot.title = element_text(size = 1.2*GGPLOTSTSIZE, face = "bold"),
        plot.subtitle=element_text(size=GGPLOTSTSIZE, face = "bold"),
        legend.spacing.y = unit(0.3, 'cm') )
    #     ylim(c(-0.25, 0.13))
    pg1 <- pg1 + labs(subtitle = "Additive ACE-DLNM: h(temp)")
    ggsave(pg1, file = file.path("figures/otherterms/", paste0("NAPS-aceDLNMadditive-", region.choose, "-", response.type, "-max14", "-htemp.pdf")), width = PLOTWIDTH, height = PLOTHEIGHT)


    ## h(t)
    starting.date <- as.Date("2001-01-01")
    gt_df <- filter(summ$smooth$est$smooth, var == "t")
    gt_df$t <- starting.date + gt_df$x
    pg2 <- ggplot(data = gt_df, aes(x = t, y = mode))
    pg2 <- pg2 + geom_line(linewidth = 2, color = "black")
    pg2 <- pg2 + geom_ribbon(aes(x = t, ymax = ul, ymin = ll), alpha = 0.6, fill = "grey")
    pg2 <- pg2 + ylab("Long-Term Trend") + xlab("Time")
    pg2 <- pg2 + theme(text = element_text(size = GGPLOTTEXTSIZE),
        legend.text=element_text(size=GGPLOTLEGENDSIZE),
        plot.title = element_text(size = 1.2*GGPLOTSTSIZE, face = "bold"),
        plot.subtitle=element_text(size=GGPLOTSTSIZE, face = "bold"),
        legend.spacing.y = unit(0.3, 'cm') ) + 
        scale_x_date(date_breaks = "2 years", date_labels = "%Y")
    #     ylim(c(-0.22, 0.3))
    pg2 <- pg2 + labs(subtitle = "Additive ACE-DLNM: h(t)")
    ggsave(pg2, file = file.path("figures/otherterms/", paste0("NAPS-aceDLNMadditive-", region.choose, "-", response.type, "-max14", "-ht.pdf")), width = PLOTWIDTH, height = PLOTHEIGHT)



    ## h(month)
    gt_df <- filter(summ$smooth$est$smooth, var == "month")
    pg2 <- ggplot(data = gt_df, aes(x = x, y = mode))
    pg2 <- pg2 + geom_line(linewidth = 2, color = "black")
    pg2 <- pg2 + geom_ribbon(aes(x = x, ymax = ul, ymin = ll), alpha = 0.6, fill = "grey")
    pg2 <- pg2 + ylab("Seasonality") + xlab("Month")
    pg2 <- pg2 + theme(text = element_text(size = GGPLOTTEXTSIZE),
        legend.text=element_text(size=GGPLOTLEGENDSIZE),
        plot.title = element_text(size = 1.2*GGPLOTSTSIZE, face = "bold"),
        plot.subtitle=element_text(size=GGPLOTSTSIZE, face = "bold"),
        legend.spacing.y = unit(0.3, 'cm') )  + 
        scale_x_continuous(breaks=seq(0,12,1))
    #     ylim(c(-0.48, 0.4))
    pg2 <- pg2 + labs(subtitle = "Additive ACE-DLNM: h(month)")
    ggsave(pg2, file = file.path("figures/otherterms/", paste0("NAPS-aceDLNMadditive-", region.choose, "-", response.type, "-max14", "-hmonth.pdf")), width = PLOTWIDTH, height = PLOTHEIGHT)



    if(dim(results$CI.sample$eta_sample_mat)[1] == 0) {
        etaname_aceDLNMadditive <- file.path("summary", paste0("eta_NAPS_aceDLNMadditive_maxL14_",region.choose, "_", response.type, "_", exposure.choose, ".RData"))
        load(etaname_aceDLNMadditive)
        results$eta$est <- eta.aceDLNMadditive$eta$est
    }
        

    # res <- residuals_new(results, plot = FALSE)
    res <- residuals(results, plot = FALSE)
    

    qq_dlnm <- res$p.qq + 
        theme_bw() + 
        theme(text = element_text(size = GGPLOTTEXTSIZE),
            legend.text=element_text(size=GGPLOTLEGENDSIZE),
            plot.title = element_text(size = 1.2*GGPLOTSTSIZE, face = "bold"),
            plot.subtitle=element_text(size=GGPLOTSTSIZE, face = "bold"),
            legend.spacing.y = unit(0.3, 'cm'),
            panel.grid.major = element_blank(), 
            panel.grid.minor = element_blank()) + 
        labs(subtitle = "Additive ACE-DLNM: QQ-Plot")
    res_dlnm <- res$p.res + # ylim(-5,5) + 
            theme_bw() + 
            scale_x_continuous(breaks = seq(0, 5477, by = round(5477/30))) +
            theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)) + 
            theme(text = element_text(size = GGPLOTTEXTSIZE),
                    legend.text=element_text(size=GGPLOTLEGENDSIZE),
                    plot.title = element_text(size = 1.2*GGPLOTSTSIZE, face = "bold"),
                    plot.subtitle=element_text(size=GGPLOTSTSIZE, face = "bold"),
                    legend.spacing.y = unit(0.3, 'cm'),
                    panel.grid.major = element_blank(), panel.grid.minor = element_blank()) + 
            labs(subtitle = "Additive ACE-DLNM: Residual Plot")
    

    p_res <- ggpubr::ggarrange(res_dlnm, qq_dlnm, nrow=1, common.legend = TRUE, legend="right")
    p_res <- annotate_figure(p_res, top = text_grob(paste0("Additive ACE-DLNM: ",response.label, "\n"), 
                    color = "black", face = "bold", size = 1.2*GGPLOTSTSIZE))

    ggsave(p_res, file = file.path("figures/otherterms/", paste0("NAPS-aceDLNMadditive-", region.choose, "-", response.type, "-max14", "-res.pdf")), width = 2*PLOTWIDTH, height = PLOTHEIGHT)




    object <- results
    for (cd in unique(dat.fit$CD)) {
        cat(cd, "\n")
        CD_name <- CD_dir[cd]
        cd.id <- object$modeldata %>%
            mutate(row_id = row_number()) %>%
            filter(CD == cd) %>%
            pull(row_id)
        data.cd <- filter(object$modeldata, CD == cd)
        y <- data.cd$y

        t <- data.cd$t
        eta <- object$eta$est

        mu <- exp(eta[cd.id])

        theta <- exp(object$point$log_theta) # theta
        sample.id <- 1:length(y)
        

        set.seed(123)
        rqr <- mapply(function(yi, mui){
            ai <- pnbinom(yi-1, size = theta, mu = mui)
            bi <- pnbinom(yi, size = theta, mu = mui)
            ui <- runif(1, min = ai, max = bi)
            ri <- qnorm(ui)
            return(ri)
        },
        y[sample.id], mu[sample.id])
        
        

        res <- list(res = data.frame(rqr = rqr,
                                    y = y[sample.id],
                                    mu = mu[sample.id],
                                    #    x = x[sample.id],
                                    t = t[sample.id]),
                    p.qq = NULL,
                    p.res = NULL
                    )

        p.qq <- ggplot(data.frame(xx = rqr), aes(sample = xx)) + stat_qq() + stat_qq_line() + xlab("Theoretical quantiles") + ylab("Sample quantiles") + theme_bw()
        res$p.qq <- p.qq
        p.res <- ggplot(data.frame(t = t[sample.id], xx = rqr), aes(x = t, y = xx)) +
            geom_point() + geom_hline(yintercept = 0) +
            scale_x_continuous(breaks = seq(min(res$res$t), max(res$res$t), by = round((max(res$res$t) - min(res$res$t))/50))) +
            xlab("Time") + ylab("Randomized Quantile Residuals") + theme_bw() +
            theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))
        res$p.res <- p.res

        # res$res %>% filter(abs(rqr) > 2.5) %>% mutate(date = t + starting.date) %>% select(date) %>% arrange(date)

        qq_dlnm <- res$p.qq + 
            theme_bw() + 
            theme(text = element_text(size = GGPLOTTEXTSIZE),
                legend.text=element_text(size=GGPLOTLEGENDSIZE),
                plot.title = element_text(size = 1.2*GGPLOTSTSIZE, face = "bold"),
                plot.subtitle=element_text(size=GGPLOTSTSIZE, face = "bold"),
                legend.spacing.y = unit(0.3, 'cm'),
                panel.grid.major = element_blank(), 
                panel.grid.minor = element_blank()) + 
            labs(subtitle = "Additive ACE-DLNM: QQ-Plot")
        res_dlnm <- res$p.res + # ylim(-5,5) + 
                theme_bw() + 
                scale_x_continuous(breaks = seq(0, 5477, by = round(5477/30))) +
                theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)) + 
                theme(text = element_text(size = GGPLOTTEXTSIZE),
                        legend.text=element_text(size=GGPLOTLEGENDSIZE),
                        plot.title = element_text(size = 1.2*GGPLOTSTSIZE, face = "bold"),
                        plot.subtitle=element_text(size=GGPLOTSTSIZE, face = "bold"),
                        legend.spacing.y = unit(0.3, 'cm'),
                        panel.grid.major = element_blank(), panel.grid.minor = element_blank()) + 
                labs(subtitle = "Additive ACE-DLNM: Residual Plot")
        p_acf <- autoplot(acf(res$res$rqr, plot = FALSE)) +
            labs(
                title = "Autocorrelation Function",
                x = "Lag",
                y = "ACF"
            ) + 
            theme(text = element_text(size = GGPLOTTEXTSIZE),
                        legend.text=element_text(size=GGPLOTLEGENDSIZE),
                        plot.title = element_text(size = 1.05*GGPLOTSTSIZE, face = "bold"),
                        plot.subtitle=element_text(size=GGPLOTSTSIZE, face = "bold"),
                        legend.spacing.y = unit(0.3, 'cm'),
                        panel.grid.major = element_blank(), panel.grid.minor = element_blank())


        p_res <- ggpubr::ggarrange(res_dlnm, qq_dlnm, p_acf, nrow=1, common.legend = TRUE, legend="right")
        p_res <- annotate_figure(p_res, top = text_grob(paste0("Additive ACE-DLNM: ",response.label, " (", CD_name, ")\n"), 
        color = "black", face = "bold", size = 1.2*GGPLOTSTSIZE))

        ggsave(p_res, file = file.path("figures/otherterms/", paste0("NAPS-aceDLNMadditive-", region.choose, "-", response.type, "-max14-", cd,"-res.pdf")), width = 3*PLOTWIDTH, height = PLOTHEIGHT)
    }    

    ###### Additive DRF-DLNM  ################
    modelname_drfDLNMadditive <- file.path("results", paste0("NAPS_drfDLNMadditive_maxL14_",region.choose, "_", response.type, "_", exposure.choose, ".RData"))
    cat("Load model data")
    load(modelname_drfDLNMadditive)
    
    x1.Q1 <- quantile(dat.fit$PM25, 0.25)
    x1.Q2 <- quantile(dat.fit$PM25, 0.5)
    x1.Q3 <- quantile(dat.fit$PM25, 0.75)
    

    x2.Q1 <- quantile(dat.fit$O3, 0.25)
    x2.Q2 <- quantile(dat.fit$O3, 0.5)
    x2.Q3 <- quantile(dat.fit$O3, 0.75)
    
    x3.Q1 <- quantile(dat.fit$NO2, 0.25)
    x3.Q2 <- quantile(dat.fit$NO2, 0.5)
    x3.Q3 <- quantile(dat.fit$NO2, 0.75)

    Q1.list <- list(x1 = x1.Q1, x2 = x2.Q1, x3 = x3.Q1)
    Q2.list <- list(x1 = x1.Q2, x2 = x2.Q2, x3 = x3.Q2)
    Q3.list <- list(x1 = x1.Q3, x2 = x2.Q3, x3 = x3.Q3)
    
    B_inner_1 <- results$data$B_inner[[1]]
    E.mode.quantile1 <- quantile(B_inner_1, c(0.0025, 0.9975))
    E.eval1 <- seq(E.mode.quantile1[1], E.mode.quantile1[2], length.out = 100)
    E.eval1 <- c(x1.Q1, x1.Q2, x1.Q3, E.eval1)
    E.eval1 <- sort(E.eval1)

    B_inner_2 <- results$data$B_inner[[2]]
    E.mode.quantile2 <- quantile(B_inner_2, c(0.0025, 0.9975))
    E.eval2 <- seq(E.mode.quantile2[1], E.mode.quantile2[2], length.out = 100)
    E.eval2 <- c(x2.Q1, x2.Q2, x2.Q3, E.eval2)
    E.eval2 <- sort(E.eval2)

    B_inner_3 <- results$data$B_inner[[3]]
    E.mode.quantile3 <- quantile(B_inner_3, c(0.0025, 0.9975))
    E.eval3 <- seq(E.mode.quantile3[1], E.mode.quantile3[2], length.out = 100)
    E.eval3 <- c(x3.Q1, x3.Q2, x3.Q3, E.eval3)
    E.eval3 <- sort(E.eval3)
    

    E.mode.quantile.list <- list(x1 = E.mode.quantile1, x2 = E.mode.quantile2, x3 = E.mode.quantile3)
    summ.all <- summary(results, 
        E.eval.list = list(E.eval1, E.eval2, E.eval3), 
        cen = c(x1.Q1, x2.Q1, x3.Q1), plot = FALSE)


    for (x.name in c("x1","x2","x3")) {
        summ <- summ.all[[x.name]]
        E.mode.quantile <- E.mode.quantile.list[[x.name]]
        exposure.name <- switch(x.name,
                                "x1" = "PM2.5",
                                "x2" = "O3",
                                "x3" = "NO2")
    
        surface.df <- summ$est$surface
        surface.df <- surface.df %>%
            filter(E %in% seq(E.mode.quantile[1], E.mode.quantile[2], length.out = 100)) %>%
            filter(l %in% seq(0, 14, by = 1))
        ylimu <- max(surface.df$ul)
        yliml <- min(surface.df$ll)

        pdf(file = file.path("figures", paste0("NAPS-drfDLNMadditive-",exposure.name,"-",region.choose, "-", response.type, "-surface.pdf")),
            width = 6, height = 5)
        par(mar = c(2, 2, 2, 2))

        persp(seq(E.mode.quantile[1], E.mode.quantile[2], length.out = 100), seq(0, 14, by = 1), 
            matrix(surface.df$mode, nrow = 100, ncol = 15),
            xlab = "Index", ylab = "Lag", zlab = "", 
            main = paste0("Additive DRF-DLNM: ", response.label, "\n Point Estimate: ", exposure.name),
            phi=25,cex.axis=0.7,cex.lab=0.8,nticks=9,
            col = "lightblue",
            cex.main = 0.8,
            ticktype = "detailed",
            zlim = c(yliml, ylimu),
            theta=230)
        dev.off()



        pdf(file = file.path("figures", paste0("NAPS-drfDLNMadditive-",exposure.name,"-",region.choose, "-", response.type, "-surface-ul.pdf")),
            width = 6, height = 5)
        par(mar = c(2, 2, 2, 2))

        persp(seq(E.mode.quantile[1], E.mode.quantile[2], length.out = 100), seq(0, 14, by = 1), 
            matrix(surface.df$ul, nrow = 100, ncol = 15),
            xlab = "Index", ylab = "Lag", zlab = "", 
            main = paste0("Additive DRF-DLNM: ", response.label, "\n Upper 95% CI: ", exposure.name),
            phi=25,cex.axis=0.7,cex.lab=0.8,nticks=9,
            col = "lightblue",
            cex.main = 0.8,
            ticktype = "detailed",
            zlim = c(yliml, ylimu),
            theta=230)
        dev.off()


        pdf(file = file.path("figures", paste0("NAPS-drfDLNMadditive-",exposure.name,"-",region.choose, "-", response.type, "-surface-ll.pdf")),
            width = 6, height = 5)
        par(mar = c(2, 2, 2, 2))

        persp(seq(E.mode.quantile[1], E.mode.quantile[2], length.out = 100), seq(0, 14, by = 1), 
            matrix(surface.df$ll, nrow = 100, ncol = 15),
            xlab = "Index", ylab = "Lag", zlab = "", 
            main = paste0("Additive DRF-DLNM: ", response.label, "\n Lower 95% CI: ", exposure.name),
            phi=25,cex.axis=0.7,cex.lab=0.8,nticks=9,
            col = "lightblue",
            cex.main = 0.8,
            ticktype = "detailed",
            zlim = c(yliml, ylimu),
            theta=230)
        dev.off()


        ## draw figures
        Q1 <- Q1.list[[x.name]]
        Q2 <- Q2.list[[x.name]]
        Q3 <- Q3.list[[x.name]]

        lag.draw1 <- filter(summ$est$surface, summ$est$surface$E == Q2)

        lag.draw2 <- filter(summ$est$surface, summ$est$surface$E == Q3)




        E.draw1 <- filter(summ$est$surface, summ$est$surface$l == 0)

        E.draw2 <- filter(summ$est$surface, summ$est$surface$l == 3)

        E.draw3 <- filter(summ$est$surface, summ$est$surface$l == 14)

        ylimul <- max(lag.draw2$ul, lag.draw1$ul, E.draw1$ul, E.draw2$ul, E.draw3$ul)
        ylimll <- min(lag.draw2$ll, lag.draw1$ll, E.draw1$ll, E.draw2$ll, E.draw3$ll)



        pw1.sid <- ggplot(data = lag.draw1, aes(x = l, y = mode))
        pw1.sid <- pw1.sid + #geom_line(aes(x = l, y = ul), linetype = "dashed", linewidth = 1.5, alpha = 0.7, color = "#2c7bb6") + 
            #geom_line(aes(x = l, y = ll), linetype = "dashed", linewidth = 1.5, alpha = 0.7, color = "#2c7bb6")
            geom_ribbon(aes(x = l, ymax = ul, ymin = ll), alpha = 0.6, fill = "grey")
        pw1.sid <- pw1.sid + geom_line(linewidth = 2, color = "black")
        pw1.sid <- pw1.sid + xlab("Lag") + ylab(expression(psi))
        pw1.sid <- pw1.sid + theme(text = element_text(size = GGPLOTTEXTSIZE),
            legend.text=element_text(size=GGPLOTLEGENDSIZE),
            plot.title = element_text(size = GGPLOTSTSIZE, face = "bold"),
            plot.subtitle=element_text(size=GGPLOTSTSIZE, face = "bold"),
            legend.spacing.y = unit(0.3, 'cm') )
            # ylim(c(-1,1.1))
        pw1.sid <- pw1.sid + 
            scale_x_continuous(breaks=seq(0,results$data$maxL,1))
        # pw1.sid <- pw1.sid + labs(subtitle = paste0("Single Index DRF-DLNM \nExposure Levels at the 25% Quantile; Index = ", round(Q1,1)), #: PM2.5, O3, NO2
        #                        title = response.label)
        pw1.sid <- pw1.sid + labs(subtitle = paste0("Exposure Levels at 50% Quantile\nIndex = ", round(Q2,1)))
        pw1.sid <- pw1.sid + ylim(c(ylimll, ylimul)) + 
            scale_y_continuous(
                    limits = c(ylimll, ylimul)
                    # breaks = seq(ylimll, ylimul, by = 0.01),
                    # labels = scales::number_format(accuracy = 0.01)
                ) # + geom_hline(yintercept = 0, linewidth = 1, alpha = 0.7) 

        ggsave(pw1.sid, file = file.path("figures", paste0("NAPS-drfDLNMadditive-", exposure.name, "-",region.choose, "-", response.type, "-lag-Q2.pdf")), width = PLOTWIDTH, height = PLOTHEIGHT)

        pw2.sid <- ggplot(data = lag.draw2, aes(x = l, y = mode))
        pw2.sid <- pw2.sid + #geom_line(aes(x = l, y = ul), linetype = "dashed", linewidth = 1.5, alpha = 0.7, color = "#2c7bb6") + 
            #geom_line(aes(x = l, y = ll), linetype = "dashed", linewidth = 1.5, alpha = 0.7, color = "#2c7bb6")
            geom_ribbon(aes(x = l, ymax = ul, ymin = ll), alpha = 0.6, fill = "grey")
        pw2.sid <- pw2.sid + geom_line(linewidth = 2, color = "black")
        pw2.sid <- pw2.sid + xlab("Lag") + ylab(expression(psi))
        pw2.sid <- pw2.sid + theme(text = element_text(size = GGPLOTTEXTSIZE),
            legend.text=element_text(size=GGPLOTLEGENDSIZE),
            plot.title = element_text(size = GGPLOTSTSIZE, face = "bold"),
            plot.subtitle=element_text(size=GGPLOTSTSIZE, face = "bold"),
            legend.spacing.y = unit(0.3, 'cm') )
            # ylim(c(-1,1.1))
        pw2.sid <- pw2.sid + 
            scale_x_continuous(breaks=seq(0,results$data$maxL,1))
        # pw2.sid <- pw2.sid + labs(subtitle = paste0("Single Index DRF-DLNM \nExposure Levels at the 75% Quantile; Index = ", round(Q3,1)), #: PM2.5, O3, NO2
        #                        title = response.label)
        pw2.sid <- pw2.sid + labs(subtitle = paste0("Exposure Levels at 75% Quantile\nIndex = ", round(Q3,1)))
        pw2.sid <- pw2.sid + ylim(c(ylimll, ylimul)) + 
            scale_y_continuous(
                    limits = c(ylimll, ylimul)
                    # breaks = seq(ylimll, ylimul, by = 0.01)
                    # labels = scales::number_format(accuracy = 0.01)
                ) # + geom_hline(yintercept = 0, linewidth = 1, alpha = 0.7) 

        ggsave(pw2.sid, file = file.path("figures", paste0("NAPS-drfDLNMadditive-", exposure.name, "-",region.choose, "-", response.type, "-lag-Q3.pdf")), width = PLOTWIDTH, height = PLOTHEIGHT)


        pf1.sid <- ggplot(data = E.draw1, aes(x = E, y = mode))
        pf1.sid <- pf1.sid + geom_ribbon(aes(ymax = ul, ymin = ll), alpha = 0.6, fill = "grey")
        pf1.sid <- pf1.sid + geom_line(linewidth = 2, color = "black")
        pf1.sid <- pf1.sid + ylab(expression(psi)) + xlab("Index")
        pf1.sid <- pf1.sid + theme(text = element_text(size = GGPLOTTEXTSIZE),
            legend.text=element_text(size=GGPLOTLEGENDSIZE),
            plot.title = element_text(size = GGPLOTSTSIZE, face = "bold"),
            plot.subtitle=element_text(size=GGPLOTSTSIZE, face = "bold"),
            legend.spacing.y = unit(0.3, 'cm') ) + 
            geom_hline(yintercept = 0, linewidth = 1, alpha = 0.7) 

            # ylim(c(-0.06, 0.03))
            # xlim(c(x.ll, x.ul))

        # pf1 <- pf1 + labs(subtitle = paste0("Single Index DRF-DLNM \nLag 0"),
        #                        title = response.label)
        pf1.sid <- pf1.sid + labs(subtitle = paste0("Lag = 0"))
        pf1.sid <- pf1.sid + ylim(c(ylimll, ylimul))
        ggsave(pf1.sid, file = file.path("figures", paste0("NAPS-drfDLNMadditive-", exposure.name, "-",region.choose, "-", response.type, "-E-lag0.pdf")), width = PLOTWIDTH, height = PLOTHEIGHT)


        pf2.sid <- ggplot(data = E.draw2, aes(x = E, y = mode))
        pf2.sid <- pf2.sid + geom_ribbon(aes(ymax = ul, ymin = ll), alpha = 0.6, fill = "grey")
        pf2.sid <- pf2.sid + geom_line(linewidth = 2, color = "black")
        pf2.sid <- pf2.sid + ylab(expression(psi)) + xlab("Index")
        pf2.sid <- pf2.sid + theme(text = element_text(size = GGPLOTTEXTSIZE),
            legend.text=element_text(size=GGPLOTLEGENDSIZE),
            plot.title = element_text(size = GGPLOTSTSIZE, face = "bold"),
            plot.subtitle=element_text(size=GGPLOTSTSIZE, face = "bold"),
            legend.spacing.y = unit(0.3, 'cm') ) + 
            geom_hline(yintercept = 0, linewidth = 1, alpha = 0.7) 

        # pf2 <- pf2 + labs(subtitle = paste0("Single Index DRF-DLNM \nLag 3"),
        #                        title = response.label)
        pf2.sid <- pf2.sid + labs(subtitle = paste0("Lag = 3"))
        pf2.sid <- pf2.sid + ylim(c(ylimll, ylimul))
        ggsave(pf2.sid, file = file.path("figures", paste0("NAPS-drfDLNMadditive-", exposure.name, "-",region.choose, "-", response.type, "-E-lag3.pdf")), width = PLOTWIDTH, height = PLOTHEIGHT)



        pf3.sid <- ggplot(data = E.draw3, aes(x = E, y = mode))
        pf3.sid <- pf3.sid + geom_ribbon(aes(ymax = ul, ymin = ll), alpha = 0.6, fill = "grey")
        pf3.sid <- pf3.sid + geom_line(linewidth = 2, color = "black")
        pf3.sid <- pf3.sid + ylab(expression(psi)) + xlab("Index")
        pf3.sid <- pf3.sid + theme(text = element_text(size = GGPLOTTEXTSIZE),
            legend.text=element_text(size=GGPLOTLEGENDSIZE),
            plot.title = element_text(size = GGPLOTSTSIZE, face = "bold"),
            plot.subtitle=element_text(size=GGPLOTSTSIZE, face = "bold"),
            legend.spacing.y = unit(0.3, 'cm') ) + 
            geom_hline(yintercept = 0, linewidth = 1, alpha = 0.7) 

        # pf3 <- pf3 + labs(subtitle = paste0("Single Index DRF-DLNM \nLag 14"),
        #                        title = response.label)
        pf3.sid <- pf3.sid + labs(subtitle = paste0("Lag = 14"))
        pf3.sid <- pf3.sid + ylim(c(ylimll, ylimul))
        ggsave(pf3.sid, file = file.path("figures", paste0("NAPS-drfDLNMadditive-", exposure.name, "-",region.choose, "-", response.type, "-E-lag14.pdf")), width = PLOTWIDTH, height = PLOTHEIGHT)


        # create an empty plot
        p.null <- ggplot() + theme_void()
        p.combine <- ggarrange(pw1.sid, pw2.sid, p.null, pf1.sid, pf2.sid, pf3.sid, ncol=3, nrow=2)
        p.combine <- annotate_figure(p.combine, top = text_grob(paste0("Additive DRF-DLNM: ",response.label, "\n", exposure.name, "\n"), 
                    color = "black", face = "bold", size = 1.2*GGPLOTSTSIZE))
        ggsave(p.combine, file = file.path("figures", paste0("NAPS-drfDLNMadditive-", exposure.name, "-",region.choose, "-", response.type, "-main.pdf")), width = 3*PLOTWIDTH, height = 2.1*PLOTHEIGHT)



    }


    ##### other smooth terms from the additive drfDLNM
    summ <- summ.all$smooth
    ## h(temp)
    pg1 <- ggplot(data = filter(summ$est$smooth, var == "temp"), aes(x = x, y = mode))
    pg1 <- pg1 + geom_line(linewidth = 2, color = "black")
    pg1 <- pg1 + geom_ribbon(aes(x = x, ymax = ul, ymin = ll), alpha = 0.6, fill = "grey")
    pg1 <- pg1 + ylab("Association of Temperature") + xlab("Temperature")
    pg1 <- pg1 + theme(text = element_text(size = GGPLOTTEXTSIZE),
        legend.text=element_text(size=GGPLOTLEGENDSIZE),
        plot.title = element_text(size = 1.2*GGPLOTSTSIZE, face = "bold"),
        plot.subtitle=element_text(size=GGPLOTSTSIZE, face = "bold"),
        legend.spacing.y = unit(0.3, 'cm') )
    #     ylim(c(-0.25, 0.13))
    pg1 <- pg1 + labs(subtitle = "Additive DRF-DLNM: h(temp)")
    ggsave(pg1, file = file.path("figures/otherterms/", paste0("NAPS-drfDLNMadditive-", region.choose, "-", response.type, "-max14", "-htemp.pdf")), width = PLOTWIDTH, height = PLOTHEIGHT)


    ## h(t)
    starting.date <- as.Date("2001-01-01")
    gt_df <- filter(summ$est$smooth, var == "t")
    gt_df$t <- starting.date + gt_df$x
    pg2 <- ggplot(data = gt_df, aes(x = t, y = mode))
    pg2 <- pg2 + geom_line(linewidth = 2, color = "black")
    pg2 <- pg2 + geom_ribbon(aes(x = t, ymax = ul, ymin = ll), alpha = 0.6, fill = "grey")
    pg2 <- pg2 + ylab("Long-Term Trend") + xlab("Time")
    pg2 <- pg2 + theme(text = element_text(size = GGPLOTTEXTSIZE),
        legend.text=element_text(size=GGPLOTLEGENDSIZE),
        plot.title = element_text(size = 1.2*GGPLOTSTSIZE, face = "bold"),
        plot.subtitle=element_text(size=GGPLOTSTSIZE, face = "bold"),
        legend.spacing.y = unit(0.3, 'cm') ) + 
        scale_x_date(date_breaks = "2 years", date_labels = "%Y")
    #     ylim(c(-0.22, 0.3))
    pg2 <- pg2 + labs(subtitle = "Additive DRF-DLNM: h(t)")
    ggsave(pg2, file = file.path("figures/otherterms/", paste0("NAPS-drfDLNMadditive-", region.choose, "-", response.type, "-max14", "-ht.pdf")), width = PLOTWIDTH, height = PLOTHEIGHT)



    ## h(month)
    gt_df <- filter(summ$est$smooth, var == "month")
    pg2 <- ggplot(data = gt_df, aes(x = x, y = mode))
    pg2 <- pg2 + geom_line(linewidth = 2, color = "black")
    pg2 <- pg2 + geom_ribbon(aes(x = x, ymax = ul, ymin = ll), alpha = 0.6, fill = "grey")
    pg2 <- pg2 + ylab("Seasonality") + xlab("Month")
    pg2 <- pg2 + theme(text = element_text(size = GGPLOTTEXTSIZE),
        legend.text=element_text(size=GGPLOTLEGENDSIZE),
        plot.title = element_text(size = 1.2*GGPLOTSTSIZE, face = "bold"),
        plot.subtitle=element_text(size=GGPLOTSTSIZE, face = "bold"),
        legend.spacing.y = unit(0.3, 'cm') )  + 
        scale_x_continuous(breaks=seq(0,12,1))
    #     ylim(c(-0.48, 0.4))
    pg2 <- pg2 + labs(subtitle = "Additive DRF-DLNM: h(month)")
    ggsave(pg2, file = file.path("figures/otherterms/", paste0("NAPS-drfDLNMadditive-", region.choose, "-", response.type, "-max14", "-hmonth.pdf")), width = PLOTWIDTH, height = PLOTHEIGHT)


    if(dim(results$CI.sample$eta_sample_mat)[1] == 0) {
        etaname_drfDLNMadditive <- file.path("summary", paste0("eta_NAPS_drfDLNMadditive_maxL14_",region.choose, "_", response.type, "_", exposure.choose, ".RData"))
        load(etaname_drfDLNMadditive)
        results$eta$est <- eta.drfDLNMadditive$eta$est
    }
        

    
    res <- residuals(results, plot = FALSE)

    qq_dlnm <- res$p.qq + 
        theme_bw() + 
        theme(text = element_text(size = GGPLOTTEXTSIZE),
            legend.text=element_text(size=GGPLOTLEGENDSIZE),
            plot.title = element_text(size = 1.2*GGPLOTSTSIZE, face = "bold"),
            plot.subtitle=element_text(size=GGPLOTSTSIZE, face = "bold"),
            legend.spacing.y = unit(0.3, 'cm'),
            panel.grid.major = element_blank(), 
            panel.grid.minor = element_blank()) + 
        labs(subtitle = "Additive DRF-DLNM: QQ-Plot")
    res_dlnm <- res$p.res + # ylim(-5,5) + 
            theme_bw() + 
            scale_x_continuous(breaks = seq(0, 5477, by = round(5477/30))) +
            theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)) + 
            theme(text = element_text(size = GGPLOTTEXTSIZE),
                    legend.text=element_text(size=GGPLOTLEGENDSIZE),
                    plot.title = element_text(size = 1.2*GGPLOTSTSIZE, face = "bold"),
                    plot.subtitle=element_text(size=GGPLOTSTSIZE, face = "bold"),
                    legend.spacing.y = unit(0.3, 'cm'),
                    panel.grid.major = element_blank(), panel.grid.minor = element_blank()) + 
            labs(subtitle = "Additive DRF-DLNM: Residual Plot")
    
    p_res <- ggpubr::ggarrange(res_dlnm, qq_dlnm, nrow=1, common.legend = TRUE, legend="right")
    p_res <- annotate_figure(p_res, top = text_grob(paste0("Additive DRF-DLNM: ",response.label, "\n"), 
                    color = "black", face = "bold", size = 1.2*GGPLOTSTSIZE))

    ggsave(p_res, file = file.path("figures/otherterms/", paste0("NAPS-drfDLNMadditive-", region.choose, "-", response.type, "-max14", "-res.pdf")), width = 2*PLOTWIDTH, height = PLOTHEIGHT)



    object <- results
    for (cd in unique(dat.fit$CD)) {
        cat(cd, "\n")
        CD_name <- CD_dir[cd]
        cd.id <- object$modeldata %>%
            mutate(row_id = row_number()) %>%
            filter(CD == cd) %>%
            pull(row_id)
        data.cd <- filter(object$modeldata, CD == cd)
        y <- data.cd$y
        t <- data.cd$t
        eta <- object$eta$est

        mu <- exp(eta[cd.id])

        theta <- exp(object$point$log_theta) # theta
        sample.id <- 1:length(y)
        

        set.seed(123)
        rqr <- mapply(function(yi, mui){
            ai <- pnbinom(yi-1, size = theta, mu = mui)
            bi <- pnbinom(yi, size = theta, mu = mui)
            ui <- runif(1, min = ai, max = bi)
            ri <- qnorm(ui)
            return(ri)
        },
        y[sample.id], mu[sample.id])
        
        

        res <- list(res = data.frame(rqr = rqr,
                                    y = y[sample.id],
                                    mu = mu[sample.id],
                                    #    x = x[sample.id],
                                    t = t[sample.id]),
                    p.qq = NULL,
                    p.res = NULL
                    )

        p.qq <- ggplot(data.frame(xx = rqr), aes(sample = xx)) + stat_qq() + stat_qq_line() + xlab("Theoretical quantiles") + ylab("Sample quantiles") + theme_bw()
        res$p.qq <- p.qq
        p.res <- ggplot(data.frame(t = t[sample.id], xx = rqr), aes(x = t, y = xx)) +
            geom_point() + geom_hline(yintercept = 0) +
            scale_x_continuous(breaks = seq(min(res$res$t), max(res$res$t), by = round((max(res$res$t) - min(res$res$t))/50))) +
            xlab("Time") + ylab("Randomized Quantile Residuals") + theme_bw() +
            theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))
        res$p.res <- p.res

        # res$res %>% filter(abs(rqr) > 2.5) %>% mutate(date = t + starting.date) %>% select(date) %>% arrange(date)

        qq_dlnm <- res$p.qq + 
            theme_bw() + 
            theme(text = element_text(size = GGPLOTTEXTSIZE),
                legend.text=element_text(size=GGPLOTLEGENDSIZE),
                plot.title = element_text(size = 1.2*GGPLOTSTSIZE, face = "bold"),
                plot.subtitle=element_text(size=GGPLOTSTSIZE, face = "bold"),
                legend.spacing.y = unit(0.3, 'cm'),
                panel.grid.major = element_blank(), 
                panel.grid.minor = element_blank()) + 
            labs(subtitle = "Additive DRF-DLNM: QQ-Plot")
        res_dlnm <- res$p.res + # ylim(-5,5) + 
                theme_bw() + 
                scale_x_continuous(breaks = seq(0, 5477, by = round(5477/30))) +
                theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)) + 
                theme(text = element_text(size = GGPLOTTEXTSIZE),
                        legend.text=element_text(size=GGPLOTLEGENDSIZE),
                        plot.title = element_text(size = 1.2*GGPLOTSTSIZE, face = "bold"),
                        plot.subtitle=element_text(size=GGPLOTSTSIZE, face = "bold"),
                        legend.spacing.y = unit(0.3, 'cm'),
                        panel.grid.major = element_blank(), panel.grid.minor = element_blank()) + 
                labs(subtitle = "Additive DRF-DLNM: Residual Plot")
        p_acf <- autoplot(acf(res$res$rqr, plot = FALSE)) +
            labs(
                title = "Autocorrelation Function",
                x = "Lag",
                y = "ACF"
            ) + 
            theme(text = element_text(size = GGPLOTTEXTSIZE),
                        legend.text=element_text(size=GGPLOTLEGENDSIZE),
                        plot.title = element_text(size = 1.05*GGPLOTSTSIZE, face = "bold"),
                        plot.subtitle=element_text(size=GGPLOTSTSIZE, face = "bold"),
                        legend.spacing.y = unit(0.3, 'cm'),
                        panel.grid.major = element_blank(), panel.grid.minor = element_blank())

    
        
            p_res <- ggpubr::ggarrange(res_dlnm, qq_dlnm, p_acf, nrow=1, common.legend = TRUE, legend="right")
            p_res <- annotate_figure(p_res, top = text_grob(paste0("Additive DRF-DLNM: ",response.label, " (", CD_name, ")\n"), 
                    color = "black", face = "bold", size = 1.2*GGPLOTSTSIZE))

        ggsave(p_res, file = file.path("figures/otherterms/", paste0("NAPS-drfDLNMadditive-", region.choose, "-", response.type, "-max14-", cd,"-res.pdf")), width = 3*PLOTWIDTH, height = PLOTHEIGHT)
    } 
       
}
