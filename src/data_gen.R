# src/data_gen.R

generate_hypercube_clusters <- function(n, k, side_length, noise_sd = 1.0, seed = NULL) {
  stopifnot(n >= 2, k >= 1, side_length > 0, noise_sd > 0)
  if (!is.null(seed)) set.seed(seed)
  
  centers <- diag(side_length, nrow = n, ncol = n)
  
  X_list <- vector("list", n)
  y_list <- vector("list", n)
  
  for (i in seq_len(n)) {
    noise <- matrix(rnorm(k * n, mean = 0, sd = noise_sd), nrow = k, ncol = n)
    X_list[[i]] <- sweep(noise, 2, centers[i, ], FUN = "+")
    y_list[[i]] <- rep(i, k)
  }
  
  X <- do.call(rbind, X_list)
  y <- unlist(y_list)
  
  list(X = X, y_true = y, centers = centers)
}