# ===== BIOS611 HW5 Makefile =====

R=Rscript

.PHONY: all deps run plots report clean

all: deps run plots report

deps:
	$(R) -e "pkgs <- c('cluster','ggplot2','dplyr','readr','tidyr','plotly','rmarkdown'); \
	         ins <- pkgs[!pkgs %in% rownames(installed.packages())]; \
	         if (length(ins)) install.packages(ins, repos='https://cloud.r-project.org')"

# Task 1 + Task 2
run:
	@echo "==> Running Task 1 (Gap + kmeans) ..."
	$(R) -e "dir.create('output', showWarnings=FALSE); \
	         source('src/data_gen.R'); source('src/cluster_wrappers.R'); source('src/gap_utils.R'); \
	         set.seed(42); \
	         res <- run_sweep(ns=c(2,4,6), k_per_cluster=120, side_seq=seq(6,1,by=-1), \
	                          noise_sd=1.0, B=35, seed=42); \
	         write.csv(res, 'output/results_min.csv', row.names=FALSE)"

	@echo "==> Running Task 2 (Spectral + Gap) ..."
	$(R) -e "dir.create('output', showWarnings=FALSE); \
	         suppressPackageStartupMessages(library(cluster)); \
	         source('src/shells_gen.R'); source('src/spectral_wrappers.R'); \
	         n_shells <- 4; k_per_shell <- 100; noise_sd <- 0.1; d_threshold <- 1.0; \
	         radius_seq <- seq(10,1,by=-1); B_ref <- 50; seed0 <- 123; \
	         results_sp <- data.frame(); \
	         for (Rr in radius_seq) { \
	           dat <- generate_shell_clusters(n_shells, k_per_shell, Rr, noise_sd, seed0); \
	           K.max <- min(n_shells + 2, 8); \
	           g <- cluster::clusGap(dat$X, FUN=spectral_wrapper, K.max=K.max, B=B_ref, \
	                                 d_threshold=d_threshold, verbose=FALSE); \
	           k_hat <- cluster::maxSE(f=g$Tab[,'gap'], SE.f=g$Tab[,'SE.sim'], method='firstSEmax'); \
	           results_sp <- rbind(results_sp, data.frame(max_radius=Rr, n_shells=n_shells, \
	                            k_per_shell=k_per_shell, noise_sd=noise_sd, d_threshold=d_threshold, \
	                            K_max=K.max, B=B_ref, k_hat=k_hat)); \
	         } \
	         write.csv(results_sp, 'output/results_spectral.csv', row.names=FALSE)"

plots:
	@echo "==> Plotting Task 1 figures ..."
	$(R) -e "dir.create('plots', showWarnings=FALSE); \
	         source('src/plots.R'); \
	         plot_by_n(csv='output/results_min.csv', out_dir='plots')"

	@echo "==> Plotting Task 2 figure ..."
	$(R) -e "suppressPackageStartupMessages({library(ggplot2); library(readr)}); \
	         dfp <- readr::read_csv('output/results_spectral.csv', show_col_types=FALSE); \
	         n_shells <- 4; \
	         p <- ggplot(dfp, aes(x=max_radius, y=k_hat)) + geom_point() + geom_line() + \
	              geom_hline(yintercept=n_shells, linetype='dashed') + scale_x_reverse() + \
	              scale_y_continuous(breaks=seq(0, max(n_shells, max(dfp$k_hat, na.rm=TRUE))+1, 1)) + \
	              labs(title='Spectral Clustering + Gap: Estimated #Clusters vs Max Radius', \
	                   subtitle=sprintf('n_shells=%d, k_per_shell=%d, noise_sd=%.1f, d_threshold=%.1f, B=%d', \
	                                    n_shells, 100, 0.1, 1.0, 50), \
	                   x='Max radius (outer shell)', y='Estimated #clusters (Gap)') + theme_minimal(); \
	         ggsave('plots/spectral_vs_radius.png', p, width=7, height=4.5, dpi=150)"

report:
	@echo "==> Rendering final_report.Rmd ..."
	$(R) -e "rmarkdown::render('final_report.Rmd', clean=TRUE)"


clean:
	rm -rf output plots
	@echo "Cleaned output/ and plots/"