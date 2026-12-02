x<-readRDS('phase_1_2/results/EPIC_Hugo.rds');str(x$fit.gof);write.csv(x$fit.gof,'phase_2/results/Hugo_EPIC_fit_diagnostics.csv')
