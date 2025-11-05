# src/spectral_wrappers.R
spectral_wrapper <- function(x, k, d_threshold = 1) {
  stopifnot(is.matrix(x) || is.data.frame(x))
  X <- as.matrix(x)
  n <- nrow(X)
  if (n <= k) stop("k must be < number of points")
  
  # -- 1) Adjacency with epsilon-neighborhood -------------------------------
  dmat <- as.matrix(dist(X))
  thr <- d_threshold
  A <- (dmat < thr) * 1L
  diag(A) <- 0L
  
  # 如果图太稀疏（>10% 的点度为 0），逐步放宽阈值（最多 3 次）
  tries <- 0
  while (mean(rowSums(A) == 0) > 0.10 && tries < 3) {
    thr <- thr * 1.15
    A <- (dmat < thr) * 1L
    diag(A) <- 0L
    tries <- tries + 1
  }
  
  # 仍有孤立点：把每个孤立点连到最近邻，避免度为 0
  deg <- rowSums(A)
  if (any(deg == 0)) {
    for (i in which(deg == 0)) {
      j <- which.min(dmat[i, -i])
      j <- setdiff(seq_len(n), i)[j]
      A[i, j] <- 1L
      A[j, i] <- 1L
    }
    deg <- rowSums(A)
  }
  
  # -- 2) Symmetric normalized Laplacian -----------------------------------
  D_inv_sqrt <- diag(ifelse(deg > 0, 1 / sqrt(deg), 0), nrow = n)
  L_sym <- diag(n) - D_inv_sqrt %*% A %*% D_inv_sqrt
  
  # -- 3) Eigen-decomposition: take k smallest eigenvectors -----------------
  eig <- eigen(L_sym, symmetric = TRUE, only.values = FALSE)
  idx <- tail(seq_along(eig$values), k)         # smallest k
  U <- eig$vectors[, idx, drop = FALSE]
  
  # 行归一化；把 NaN/Inf 变 0，避免 kmeans 报错
  row_norm <- sqrt(rowSums(U^2))
  U_norm <- U / (row_norm + 1e-12)
  U_norm[!is.finite(U_norm)] <- 0
  
  # 如果很多行完全相同或全 0，给极小抖动，避免空簇
  U_embed <- U_norm + matrix(rnorm(n * k, sd = 1e-6), nrow = n)
  
  # -- 4) K-means in the embedded space ------------------------------------
  # 失败重试（更大 nstart / 更大抖动）
  km_try <- function(jitter_sd = 1e-6, nstart = 20L) {
    Ue <- U_norm + matrix(rnorm(n * k, sd = jitter_sd), nrow = n)
    stats::kmeans(Ue, centers = k, nstart = nstart, iter.max = 50)
  }
  
  fit <- try(km_try(1e-6, 20L), silent = TRUE)
  if (inherits(fit, "try-error")) fit <- try(km_try(5e-6, 30L), silent = TRUE)
  if (inherits(fit, "try-error")) fit <- km_try(1e-5, 50L)
  
  fit
}