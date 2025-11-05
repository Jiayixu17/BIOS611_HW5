# src/cluster_wrappers.R

kmeans_wrapper <- function(x, k) {
  stats::kmeans(x, centers = k, nstart = 20, iter.max = 50)
}