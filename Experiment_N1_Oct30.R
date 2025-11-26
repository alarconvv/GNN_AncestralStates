

####
# Experiment N1 - 29 Oct

# fix topology, simulate under BM 1000 ,and predict internal nodes from tip
# Hypothesis: internal node values keep implicitly the tree structure and the model; Hence I could predict internal using tips.
#
####

# Statistically, how important is the graph to predict the ancestral state 
# My guess: It will no possible because even when we could think this info is implicit
# covariance and direction is important for the method learn.

# Notes to keep in mind: 
#Each internal node represents the ancestral value of a clade formed by two descendant nodes, which may be tips or other internals.

#So — there is no direct one-to-one mapping between a tip and an internal node.
#The mapping is structured by the tree’s topology, even if we don’t give the model explicit access to it.

library(ape)
library(phytools)

### Tree simulation

set.seed(999)

# Simulate one ultrametric tree using a pure-birth (Yule) process
tree <- pbtree(b = 1, d = 0, n = 32, scale = 1.0)

# Visualize the tree
plot(tree)

# simulate multiple BM - traits

BMtraits <- fastBM(tree = tree, sig2 = 0.5,internal = TRUE,nsim = 100)

dim(BMtraits)


library(glmnet)

tip_df <- BMtraits[1:32,]

node_df <- BMtraits[33:63,]


X <- as.matrix(tip_df)      # 100 × N_tip
Y <- as.matrix(node_df)     # 100 × N_node


###################################################################

# -------------------- Setup & Data --------------------
library(ape)
library(phytools)
library(glmnet)
library(ggplot2)
library(dplyr)
library(tidyr)
library(tidyverse)

set.seed(999)
# One fixed tree (ultrametric Yule)
tree <- pbtree(b = 1, d = 0, n = 40, scale = 1.0)

# Simulate 100 BM replicates (tips + internal nodes)
# fastBM returns a matrix: rows = all nodes (tips first), cols = simulations
BMtraits <- fastBM(tree = tree, sig2 = 0.5, internal = TRUE, nsim = 10000)

# Indices for tips and internals
Ntip  <- length(tree$tip.label)
Nnode <- tree$Nnode
stopifnot(nrow(BMtraits) == (Ntip + Nnode))

# Build X (tips) and Y (internal nodes) in matrices with simulations as rows
X <- t(BMtraits[1:Ntip, , drop = FALSE])                        # (100 × Ntip)
colnames(X) <- tree$tip.label
internal_ids <- as.character((Ntip + 1):(Ntip + Nnode))
Y <- t(BMtraits[(Ntip + 1):(Ntip + Nnode), , drop = FALSE])     # (100 × Nnode)
colnames(Y) <- internal_ids

# -------------------- Train / Test split --------------------
set.seed(2025)
n  <- nrow(X)
idx <- sample.int(n, size = floor(0.8 * n))
Xtr <- X[idx, , drop = FALSE]
Ytr <- Y[idx, , drop = FALSE]
Xte <- X[-idx, , drop = FALSE]
Yte <- Y[-idx, , drop = FALSE]

# -------------------- Multivariate Ridge (glmnet) --------------------
# glmnet supports multiresponse Gaussian when Y is a matrix
set.seed(2025)
cvfit <- cv.glmnet(
  x = Xtr,
  y = Ytr,
  alpha = 0,                 # ridge
  family = "mgaussian",      # multiresponse Gaussian
  standardize = TRUE,
  type.measure = "mse",      # averaged MSE across responses
  nfolds = 10
)

# Best lambda (minimum CV error)
lambda_opt <- cvfit$lambda.min
lambda_1se <- cvfit$lambda.1se
lambda_opt

# Fit final model at lambda_opt (cvfit$glmnet.fit already trained)
# Predict on train & test
Yhat_tr <- predict(cvfit, newx = Xtr, s = lambda_opt)[,,1]  # drop last dim
Yhat_te <- predict(cvfit, newx = Xte, s = lambda_opt)[,,1]

# -------------------- Evaluation --------------------
mse <- function(y, yhat) mean((y - yhat)^2)

# Overall MSE
mse_tr_overall <- mse(Ytr, Yhat_tr)
mse_te_overall <- mse(Yte, Yhat_te)

# Per-node MSE and R2
per_node <- function(Ytrue, Ypred) {
  data.frame(
    node = colnames(Ytrue),
    MSE  = colMeans((Ytrue - Ypred)^2),
    R2   = 1 - colSums((Ytrue - Ypred)^2) / colSums((Ytrue - rowMeans(Ytrue))^2)
  )
}
perf_tr <- per_node(Ytr, Yhat_tr)
perf_te <- per_node(Yte, Yhat_te)

cat("\n=== Performance ===\n")
cat(sprintf("Train  Overall MSE: %.4f\n", mse_tr_overall))
cat(sprintf("Test   Overall MSE: %.4f\n", mse_te_overall))
cat(sprintf("Test   Median R2 across nodes: %.3f\n", median(perf_te$R2, na.rm=TRUE)))
cat(sprintf("Test   25th/75th pct R2: %.3f / %.3f\n",
            quantile(perf_te$R2, .25, na.rm=TRUE),
            quantile(perf_te$R2, .75, na.rm=TRUE)))

# -------------------- Quick Visuals --------------------
# 1) Predicted vs True for a few internal nodes
set.seed(7)
pick <- c(head(colnames(Yte),3),tail(colnames(Yte),3))
df_scatter <- data.frame(
  node = rep(pick, each = nrow(Yte)),
  true = as.vector(as.matrix(Yte[, pick, drop = FALSE])),
  pred = as.vector(as.matrix(Yhat_te[, pick, drop = FALSE]))
)

ggplot(df_scatter, aes(true, pred)) +
  geom_point(alpha = 0.7) +
  geom_abline(slope = 1, intercept = 0, linetype = 2) +
  facet_wrap(~ node, scales = "free") +
  theme_minimal(base_size = 12) +
  labs(title = "Predicted vs True (test set) for sampled internal nodes")

# 2) Heatmap of per-node R2 (test)
df_r2 <- perf_te |>
  arrange(desc(R2)) |>
  dplyr::mutate(rank = row_number())

ggplot(df_r2, aes(x = node, y = R2)) +
  geom_col() +
  theme_minimal(base_size = 12) +
  labs(title = "Per-node R² on test set (ridge)",
       x = "Internal node (ranked by R²)", y = "R²")


# -------------------- Setup & Data --------------------
library(dplyr)
library(ggplot2)

# --- 1) Empirical uncertainty from test residuals -------------------------
residuals_mat <- Yte - Yhat_te                 # sims × nodes
sd_emp <- apply(residuals_mat, 2, sd)          # per-node residual SD
mse_emp <- colMeans(residuals_mat^2)

# Node depths (distance from root to node). One value per node id.
nh <- nodeHeights(tree)[,2]
depth_all <- tapply(nh, tree$edge[,2], mean)   # named by node id (1..Ntip+Nnode)

# Keep only internal nodes
Ntip  <- length(tree$tip.label)
Nnode <- tree$Nnode
internal_ids <- as.character((Ntip+1):(Ntip+Nnode))

depth_internal <- depth_all[internal_ids]

df_unc <- data.frame(
  node  = internal_ids,
  depth = as.numeric(depth_internal),
  sd_emp = as.numeric(sd_emp[internal_ids]),
  mse_emp = as.numeric(mse_emp[internal_ids]),
  R2 = perf_te$R2[match(internal_ids, perf_te$node)]
)

# --- 2) Plot: residual SD vs. depth --------------------------------------
ggplot(df_unc, aes(x = depth, y = sd_emp)) +
  geom_point(alpha = 0.8) +
  geom_smooth(method = "loess", se = TRUE) +
  theme_minimal(base_size = 12) +
  labs(
    title = "Uncertainty of internal-node predictions vs. node depth",
    x = "Distance from root",
    y = "Residual SD (test set)"
  )

# Optional: top-10 most uncertain internal nodes
df_unc %>% arrange(desc(sd_emp)) %>% head(10)





###############################################

# ===================== One Experiment: Ridge Multiresponse =====================
suppressPackageStartupMessages({
  library(ape); library(phytools); library(glmnet)
})

run_ridge_experiment <- function(n_tips = 36, nsim = 500, sig2 = 0.7,
                                 test_frac = 0.3, seed = 999,
                                 standardize = TRUE, nfolds = 10) {
  set.seed(seed)
  
  # 1) Fixed ultrametric tree
  tree <- pbtree(b = 1, d = 0, n = n_tips, scale = 1.0)
  stopifnot(is.ultrametric(tree))
  Ntip  <- length(tree$tip.label)
  Nnode <- tree$Nnode
  internal_ids <- as.character((Ntip + 1):(Ntip + Nnode))
  
  # 2) BM sims: rows=nodes (tips first), cols=simulations
  BM <- fastBM(tree = tree, sig2 = sig2, internal = TRUE, nsim = nsim)
  
  # 3) Build X (tips) and Y (internal nodes): rows=simulations
  X <- t(BM[1:Ntip, , drop = FALSE]);      colnames(X) <- tree$tip.label
  Y <- t(BM[(Ntip+1):(Ntip+Nnode), , drop = FALSE]); colnames(Y) <- internal_ids
  
  # 4) Split
  n <- nrow(X); n_tr <- floor((1 - test_frac) * n)
  idx <- sample.int(n, size = n_tr)
  Xtr <- X[idx, , drop = FALSE];  Ytr <- Y[idx, , drop = FALSE]
  Xte <- X[-idx, , drop = FALSE]; Yte <- Y[-idx, , drop = FALSE]
  
  # 5) Ridge (multiresponse)
  set.seed(seed)
  cvfit <- cv.glmnet(
    x = Xtr, 
    y = Ytr, 
    alpha = 0,
    family = "mgaussian",
    standardize = standardize,
    gamma = c(0, 0.25, 0.5, 0.75, 1),
    type.measure = "mse",
    nfolds = nfolds
  )
  
  lambda_opt <- cvfit$lambda.min
  
  # 6) Predict + metrics
  Yhat_tr <- predict(cvfit, newx = Xtr, s = lambda_opt)[,,1]
  Yhat_te <- predict(cvfit, newx = Xte, s = lambda_opt)[,,1]
  mse <- function(y, yhat) mean((y - yhat)^2)
  
  r2_vec <- function(Ytrue, Ypred) {
    vapply(seq_len(ncol(Ytrue)), function(j){
      y <- Ytrue[, j]; yp <- Ypred[, j]
      1 - sum((y - yp)^2) / sum((y - mean(y))^2)
    }, numeric(1))
  }
  mse_tr <- mse(Ytr, Yhat_tr)
  mse_te <- mse(Yte, Yhat_te)
  r2_te  <- r2_vec(Yte, Yhat_te)
  
  # 7) Extract mapping W (tips->nodes) and b (intercepts)
  coefs_list <- coef(cvfit$glmnet.fit, s = lambda_opt)
  W <- matrix(NA_real_, nrow = ncol(Xtr), ncol = ncol(Ytr),
              dimnames = list(colnames(Xtr), colnames(Ytr)))
  b <- numeric(ncol(Ytr)); names(b) <- colnames(Ytr)
  for (j in seq_along(coefs_list)) {
    cj <- as.matrix(coefs_list[[j]])
    b[j]   <- cj[1, 1]      # intercept
    W[, j] <- cj[-1, 1]     # coefficients for tips
  }
  
  # 8) Reusable predictor
  predict_nodes <- function(Xnew) sweep(Xnew %*% W, 2, b, "+")
  
  cat("\n=== ONE RIDGE EXPERIMENT ===\n")
  cat(sprintf("Tips: %d | Internals: %d | Sims: %d\n", Ntip, Nnode, nsim))
  cat(sprintf("lambda*: %.4g | standardize=%s | folds=%d\n",
              lambda_opt, standardize, nfolds))
  cat(sprintf("Train MSE: %.4f | Test MSE: %.4f\n", mse_tr, mse_te))
  cat(sprintf("Test R2 median: %.3f | IQR: %.3f / %.3f\n",
              median(r2_te, na.rm=TRUE),
              quantile(r2_te, .25, na.rm=TRUE),
              quantile(r2_te, .75, na.rm=TRUE)))
  
  list(
    tree = tree,
    Xtr = Xtr, Ytr = Ytr, Xte = Xte, Yte = Yte,
    cvfit = cvfit, lambda = lambda_opt,
    W = W, b = b,
    predict_nodes = predict_nodes,
    metrics = list(mse_tr = mse_tr, mse_te = mse_te, r2_te = r2_te),
    model = cvfit,
    lambda_opt = lambda_opt,
    Yhat_te = Yhat_te
  )
}

# ---- run once ----
res <- run_ridge_experiment(
  n_tips = 36, nsim = 500, sig2 = 0.7,
  test_frac = 0.3, seed = 999,
  standardize = TRUE, nfolds = 10
)

# (Optional) save for reuse
# saveRDS(res[c("W","b","lambda","tree")], "ridge_mapping_single_tree.rds")

# (Optional) predict on new tips (matrix rows = new sims, columns in same tip order)
# Ypred_new <- res$predict_nodes(Xnew)


library(ggplot2)

# Prepare data
Yte <- res$Yte
#Yhat_te <- res$predict_nodes(res$Xte)

Yhat_te <- res$Yhat_te

# Pick 6 random internal nodes to visualize

pick_nodes <- sample(colnames(Yte), 6)

df_scatter <- data.frame(
  node = rep(pick_nodes, each = nrow(Yte)),
  true = as.vector(as.matrix(Yte[, pick_nodes, drop = FALSE])),
  pred = as.vector(as.matrix(Yhat_te[, pick_nodes, drop = FALSE]))
)

# Scatter plot
ggplot(df_scatter, aes(x = true, y = pred)) +
  geom_point(alpha = 0.7) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, color = "gray40") +
  facet_wrap(~ node, scales = "free") +
  theme_minimal(base_size = 12) +
  labs(
    title = "Predicted vs True Internal Node Values (Test Set)",
    x = "True (simulated)",
    y = "Predicted by Ridge model"
  )


r2_df <- data.frame(
  node = names(res$b),
  R2   = res$metrics$r2_te
)

ggplot(r2_df, aes(x = reorder(node, R2), y = R2)) +
  geom_col(fill = "skyblue") +
  coord_flip() +
  theme_minimal(base_size = 12) +
  labs(
    title = "R² per Internal Node (Test Set)",
    x = "Internal Node ID",
    y = "R²"
  )


library(dplyr)

# Compute residuals and depth
residuals_mat <- Yte - Yhat_te
sd_emp <- apply(residuals_mat, 2, sd)

depth_all <- tapply(nodeHeights(res$tree)[,2], res$tree$edge[,2], mean)
Ntip <- length(res$tree$tip.label)
internal_ids <- as.character((Ntip+1):(Ntip+res$tree$Nnode))
depth_internal <- depth_all[internal_ids]

df_unc <- data.frame(
  node = internal_ids,
  depth = as.numeric(depth_internal),
  sd_emp = as.numeric(sd_emp[internal_ids]),
  R2 = r2_df$R2[match(internal_ids, r2_df$node)]
)

ggplot(df_unc, aes(x = depth, y = sd_emp)) +
  geom_point(aes(color = R2), size = 3, alpha = 0.8) +
  scale_color_viridis_c(option = "plasma", end = 0.9) +
  geom_smooth(method = "loess", se = TRUE, color = "black") +
  theme_minimal(base_size = 12) +
  labs(
    title = "Uncertainty (Residual SD) vs Node Depth",
    x = "Distance from Root",
    y = "Residual SD",
    color = "R²"
  )

