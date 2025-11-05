# src/gap_utils.R
suppressPackageStartupMessages(library(cluster))

# ---- 1) 对给定数据 X 用 clusGap 估计簇数 ----
estimate_k_by_gap <- function(X, K.max, B = 100) {
  # 用你写好的 wrapper（已经固定了 nstart=20, iter.max=50）
  gap <- cluster::clusGap(X, FUN = kmeans_wrapper, K.max = K.max, B = B, verbose = interactive())
  # 按 Tibshirani 的 firstSEmax 规则取 \hat K
  k_hat <- cluster::maxSE(f = gap$Tab[,"gap"], SE.f = gap$Tab[,"SE.sim"], method = "firstSEmax")
  list(k_hat = k_hat, gap = gap)
}

# ---- 2) 在 (n, side_length) 网格上做仿真并汇总 ----
run_sweep <- function(
    ns = c(2,3,4,5,6),
    k_per_cluster = 200,
    side_seq = seq(6, 0.5, by = -0.25),
    noise_sd = 1.0,
    B = 100,
    seed = 42
) {
  results <- data.frame()
  set.seed(seed)
  
  for (n in ns) {
    # 经验上 K.max 给 n+3（上限不超过10）即可
    K.max <- max(2, min(n + 3, 10))
    for (L in side_seq) {
      dat <- generate_hypercube_clusters(n, k_per_cluster, L, noise_sd, seed = seed)
      est <- estimate_k_by_gap(dat$X, K.max = K.max, B = B)
      results <- rbind(results, data.frame(
        n = n,
        side_length = L,
        k_per_cluster = k_per_cluster,
        noise_sd = noise_sd,
        K_max = K.max,
        B = B,
        k_hat = est$k_hat
      ))
      message(sprintf("[Gap] n=%d, L=%.2f -> k_hat=%d", n, L, est$k_hat))
    }
  }
  results
}