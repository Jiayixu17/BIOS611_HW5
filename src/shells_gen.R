# src/shells_gen.R
# Generate n_shells concentric shells in 3D.
# Radii are evenly spaced between an inner radius (auto set) and max_radius.
# Each shell has k_per_shell points; Gaussian noise_sd adds thickness.
generate_shell_clusters <- function(n_shells, k_per_shell, max_radius, noise_sd = 0.1, seed = NULL) {
  stopifnot(n_shells >= 2, k_per_shell >= 5, max_radius > 0, noise_sd >= 0)
  if (!is.null(seed)) set.seed(seed)
  
  # Evenly spaced radii; keep inner radius > 0 to avoid degeneracy at the origin
  r_inner <- max(0.5, max_radius / (n_shells * 2))
  radii <- seq(r_inner, max_radius, length.out = n_shells)
  
  # Helper to sample a point (unit vector) uniformly on the sphere
  sample_unit_vec <- function(n) {
    v <- matrix(rnorm(n * 3), ncol = 3)
    v / sqrt(rowSums(v^2))
  }
  
  X_list <- vector("list", n_shells)
  y_list <- vector("list", n_shells)
  for (i in seq_len(n_shells)) {
    dirs <- sample_unit_vec(k_per_shell)        # directions on sphere
    base <- dirs * radii[i]                     # exact shell
    noise <- matrix(rnorm(k_per_shell * 3, sd = noise_sd), ncol = 3)
    X_list[[i]] <- base + noise                 # give thickness
    y_list[[i]] <- rep(i, k_per_shell)
  }
  X <- do.call(rbind, X_list)
  y <- unlist(y_list)
  list(X = X, y_true = y, radii = radii)
}