# Functions experiment 1

#' Simulate tip and node traits under different models and build a train/val database
#'
#' @param tree      A phylo object.
#' @param model     One of "BM", "BMmu", or "OU".
#' @param nTraitSim Number of simulated traits (columns).
#' @param valFract  Fraction of simulations reserved for validation (0–1).
#' @param sig2      Diffusion rate (used in all models).
#' @param mu        Directional trend (only used for model = "BMmu").
#' @param alpha     OU strength (only used for model = "OU").
#' @param theta     OU optimum (only used for model = "OU").
#' @param root_state Optional root state; if NULL, a sensible default is used:
#'                   0 for BM/BMmu, theta for OU.
#' @param seed      Optional random seed for reproducibility.
#'
#' @return A list with:
#'         - tree, Ntip, Nnode, ids
#'         - traitTips (nSim x Ntip)
#'         - traitNodes (nSim x Nnode)
#'         - trainID, valID
#'         - train$X, train$Y
#'         - val$X, val$Y
simulate_Trait_DataBase <- function(tree,
                                    model      = c("BM", "BMmu", "OU"),
                                    nTraitSim  = 1000,
                                    valFract   = 0.3,
                                    sig2       = 0.7,
                                    mu         = 0.5,
                                    alpha      = 2,
                                    theta      = 1,
                                    root_state = NULL,
                                    seed       = NULL) {
  # --------------------
  # Basic checks
  # --------------------
  model <- match.arg(model)
  
  if (!inherits(tree, "phylo")) {
    stop("'tree' must be a 'phylo' object.")
  }
  if (nTraitSim < 1L) {
    stop("'nTraitSim' must be >= 1.")
  }
  if (valFract <= 0 || valFract >= 1) {
    stop("'valFract' must be in (0, 1).")
  }
  if (!is.null(seed)) {
    set.seed(seed)
  }
  
  # --------------------
  # Initialize base structure
  # --------------------
  db <- list()
  db$tree  <- tree
  db$Ntip  <- length(tree$tip.label)
  db$Nnode <- tree$Nnode
  db$ids   <- as.character((db$Ntip + 1):(db$Ntip + db$Nnode))
  
  # --------------------
  # Decide root state
  # --------------------
  if (is.null(root_state)) {
    root_state <- switch(
      model,
      "BM"   = 0,
      "BMmu" = 0,
      "OU"   = theta
    )
  }
  
  # --------------------
  # Build argument list for fastBM according to model
  # --------------------
  fbm_args <- list(
    tree     = db$tree,
    a        = root_state,
    sig2     = sig2,
    internal = TRUE,
    nsim     = nTraitSim
  )
  
  if (model == "BM") {
    # pure BM: no mu, no alpha/theta
    # fastBM default mu = 0
  } else if (model == "BMmu") {
    fbm_args$mu <- mu
  } else if (model == "OU") {
    fbm_args$mu    <- 0      # OU without directional trend
    fbm_args$alpha <- alpha
    fbm_args$theta <- theta
  }
  
  # --------------------
  # Simulate traits
  # --------------------
  traits <- do.call(fastBM, fbm_args)
  # fastBM usually returns matrix (tips+nodes x nsim), but ensure that:
  if (is.null(dim(traits))) {
    traits <- matrix(traits, ncol = 1L)
  }
  
  # --------------------
  # Build tip and node matrices (sims x tips/nodes)
  # --------------------
  tip_idx   <- 1:db$Ntip
  node_idx  <- (db$Ntip + 1):(db$Ntip + db$Nnode)
  
  db$traitTips <- t(traits[tip_idx, , drop = FALSE])
  colnames(db$traitTips) <- db$tree$tip.label
  
  db$traitNodes <- t(traits[node_idx, , drop = FALSE])
  colnames(db$traitNodes) <- db$ids
  
  # --------------------
  # Train / validation split
  # --------------------
  n    <- nTraitSim
  n_tr <- floor((1 - valFract) * n)
  trainID <- sample.int(n = n, size = n_tr, replace = FALSE)
  valID   <- setdiff(1:n, trainID)
  
  db$trainID <- trainID
  db$valID   <- valID
  
  db$train <- list(
    X = db$traitTips[trainID, , drop = FALSE],
    Y = db$traitNodes[trainID, , drop = FALSE]
  )
  
  db$val <- list(
    X = db$traitTips[valID, , drop = FALSE],
    Y = db$traitNodes[valID, , drop = FALSE]
  )
  
  # Meta info
  db$model      <- model
  db$params     <- list(sig2 = sig2, mu = mu, alpha = alpha, theta = theta,
                        root_state = root_state, valFract = valFract)
  db$nTraitSim  <- nTraitSim
  
  return(db)
}


# ================================
# Metrics 
# ================================

# Internal: check shapes are compatible
.check_same_shape <- function(y_true, y_pred) {
  if (!all(dim(y_true) == dim(y_pred))) {
    stop("'y_true' and 'y_pred' must have the same dimensions.")
  }
}

# ================================
# Mean Squared Error (MSE)
# ================================

mse <- function(y_true, y_pred, na.rm = FALSE) {
  # Coerce to matrix for uniform handling
  y_true <- as.matrix(y_true)
  y_pred <- as.matrix(y_pred)
  
  .check_same_shape(y_true, y_pred)
  
  diff2 <- (y_true - y_pred)^2
  mean(diff2, na.rm = na.rm)
}

# ================================
# Coefficient of determination (R²)
# ================================
# Column-wise R² when input is matrix / data.frame,
# scalar R² when input is a vector.
r2 <- function(y_true, y_pred, na.rm = FALSE) {
  y_true <- as.matrix(y_true)
  y_pred <- as.matrix(y_pred)
  
  .check_same_shape(y_true, y_pred)
  
  # Compute R² for each column
  r2_cols <- vapply(seq_len(ncol(y_true)), function(j) {
    y  <- y_true[, j]
    yp <- y_pred[, j]
    
    if (na.rm) {
      ok <- is.finite(y) & is.finite(yp)
      y  <- y[ok]
      yp <- yp[ok]
    }
    
    ss_res <- sum((y - yp)^2)
    ss_tot <- sum((y - mean(y))^2)
    
    # Guard against division by zero (constant column)
    if (ss_tot == 0) {
      return(NA_real_)
    }
    
    1 - ss_res / ss_tot
  }, numeric(1))
  
  # If it was originally a vector, return a scalar
  if (ncol(y_true) == 1L) {
    return(r2_cols[1])
  } else {
    return(r2_cols)
  }
}



#' Simple configurable MLP for ancestral state reconstruction
#'
#' @param input_dim  Integer, number of input features.
#' @param hidden_dim Integer, number of units in hidden layers.
#' @param output_dim Integer, number of output units.
#' @param dropout   Numeric in [0, 1], dropout probability.
#'
#' @details
#' Expects inputs of shape (batch_size, input_dim) and returns
#' (batch_size, output_dim).
MLP <- nn_module(
  "MLP_ASR",
  initialize = function(input_dim, hidden_dim, output_dim, dropout = 0.0) {
    self$net <- nn_sequential(
      nn_linear(input_dim, hidden_dim),
      nn_relu(),
      nn_dropout(dropout),
      nn_linear(hidden_dim, hidden_dim),
      nn_relu(),
      nn_dropout(dropout),
      nn_linear(hidden_dim, output_dim)
    )
  },
  forward = function(x) {
    self$net(x)
  }
)



#' Build a static graph representation from a phylogenetic tree
#'
#' @param tree A \code{phylo} object with fields \code{$edge} and \code{$edge.length}.
#' @param normalize_depth Logical; if TRUE, depth is scaled to [0, 1].
#'
#' @return A list with:
#' \itemize{
#'   \item edge_index  Torch long tensor of shape (2, 2E) with undirected edges.
#'   \item edge_weight Torch float tensor of length 2E with branch lengths.
#'   \item depth       Numeric vector (length N) of node depths from the root.
#'   \item mask_tip    Torch bool tensor (length N); TRUE for tips, FALSE for internal nodes.
#'   \item Ntip        Number of tips.
#'   \item N           Total number of nodes (tips + internal).
#' }
#'
#' @details
#' Nodes are assumed to be indexed 1..N in \code{tree$edge} as in standard
#' \code{phylo} objects. Depth is computed by a simple BFS from the root.
build_static_graph_from_tree <- function(tree, normalize_depth = TRUE) {
  # -------------------------
  # Basic checks
  # -------------------------
  if (!inherits(tree, "phylo")) {
    stop("'tree' must be a 'phylo' object.")
  }
  if (is.null(tree$edge) || is.null(tree$edge.length)) {
    stop("'tree' must have 'edge' and 'edge.length' components.")
  }
  
  # -------------------------
  # Node counts
  # -------------------------
  Ntip  <- length(tree$tip.label)
  Nnode <- tree$Nnode
  N     <- Ntip + Nnode
  
  # -------------------------
  # Edge structure
  # -------------------------
  edges_pc <- tree$edge          # parent, child (node indices 1..N)
  parents  <- edges_pc[, 1]
  children <- edges_pc[, 2]
  bl       <- tree$edge.length
  
  if (length(bl) != nrow(edges_pc)) {
    stop("Length of 'edge.length' must match number of rows in 'edge'.")
  }
  
  # Undirected edges with branch-length weights
  edge_u <- rbind(parents, children)
  edge_d <- rbind(children, parents)
  edge_index <- cbind(edge_u, edge_d)    # (2, 2E)
  edge_w     <- c(bl, bl)                # length 2E
  
  edge_index_t <- torch_tensor(edge_index, dtype = torch_long())
  edge_w_t     <- torch_tensor(edge_w,     dtype = torch_float())
  
  # -------------------------
  # Depth from root (BFS)
  # -------------------------
  compute_depth <- function(N, parents, children, bl, normalize = TRUE) {
    # Identify root as node that appears as parent but never as child
    root_candidates <- setdiff(unique(parents), unique(children))
    if (length(root_candidates) == 0L) {
      stop("Cannot identify root: no parent-only node found.")
    }
    root <- as.integer(root_candidates[1])
    
    depth <- numeric(N)
    
    # group children and branch lengths by parent
    g_children <- split(children, parents)
    g_bl       <- split(bl,        parents)
    
    queue <- list(root)
    while (length(queue) > 0) {
      p <- queue[[1]]
      queue <- queue[-1]
      
      kids <- g_children[[as.character(p)]]
      if (!is.null(kids)) {
        bl_p <- g_bl[[as.character(p)]]
        for (k in seq_along(kids)) {
          ch <- kids[k]
          dlen <- bl_p[k]
          depth[ch] <- depth[p] + dlen
          queue[[length(queue) + 1]] <- ch
        }
      }
    }
    
    if (normalize && max(depth) > 0) {
      depth <- depth / max(depth)
    }
    
    depth
  }
  
  depth <- compute_depth(
    N         = N,
    parents   = parents,
    children  = children,
    bl        = bl,
    normalize = normalize_depth
  )
  
  # -------------------------
  # Tip mask
  # -------------------------
  mask_tip_logical <- (seq_len(N) <= Ntip)
  mask_tip <- torch_tensor(mask_tip_logical, dtype = torch_bool())
  
  # -------------------------
  # Return graph components
  # -------------------------
  list(
    edge_index  = edge_index_t$contiguous(),
    edge_weight = edge_w_t$contiguous(),
    depth       = depth,
    mask_tip    = mask_tip,
    Ntip        = Ntip,
    N           = N
  )
}

#' Build a graph dataset (list of samples) from a simulated database
#'
#' @param DB   A list produced by \code{simulate_Trait_DataBase()} (or similar),
#'             containing at least: \code{$tree}, \code{$train$X}, \code{$train$Y},
#'             \code{$val$X}, and \code{$val$Y}.
#' @param split Character, either \code{"train"} or \code{"val"} to select which
#'              part of the database to use.
#'
#' @return A list of length \code{n_sims}. Each element is a list with:
#' \itemize{
#'   \item \code{edges}        Torch long tensor (2, 2E), undirected edge index.
#'   \item \code{edge_weight}  Torch float tensor (2E), branch lengths.
#'   \item \code{feat}         Torch float tensor (N, 3), node features:
#'                             \code{[observed_tip_or_0_for_internal, is_tip, depth]}.
#'   \item \code{target}       Torch float tensor (N, 1), true node values (tips + nodes).
#'   \item \code{mask_tip}     Torch bool tensor (N), TRUE for tips.
#'   \item \code{mask_internal} Torch bool tensor (N), TRUE for internal nodes.
#' }
#'
#' @details
#' Internal node values are hidden in the feature vector (set to 0) but kept
#' in \code{target}. This prepares a dataset for graph-based ancestral state
#' reconstruction: the model sees tip values + structural info and predicts
#' internal states.
build_graph_dataset_from_DB <- function(DB, split = c("train", "val")) {
  # -------------------------
  # Argument checks
  # -------------------------
  split <- match.arg(split)
  
  if (is.null(DB$tree)) {
    stop("'DB' must contain a 'tree' component.")
  }
  if (is.null(DB[[split]]) ||
      is.null(DB[[split]]$X) ||
      is.null(DB[[split]]$Y)) {
    stop(sprintf("'DB$%s' must contain components 'X' and 'Y'.", split))
  }
  
  # -------------------------
  # Static tree → graph info
  # -------------------------
  static <- build_static_graph_from_tree(DB$tree)
  Ntip   <- static$Ntip
  N      <- static$N
  Nnode  <- N - Ntip
  
  # -------------------------
  # Select split data
  # -------------------------
  X <- DB[[split]]$X  # sims × tips
  Y <- DB[[split]]$Y  # sims × nodes
  
  if (ncol(X) != Ntip) {
    stop("Number of columns in X does not match Ntip.")
  }
  if (ncol(Y) != Nnode) {
    stop("Number of columns in Y does not match Nnode.")
  }
  
  n_sims <- nrow(X)
  
  # -------------------------
  # Prepare shared tensors outside the loop
  # -------------------------
  # mask_tip: (N,) bool
  mask_tip       <- static$mask_tip
  mask_internal  <- mask_tip$logical_not()
  
  # is_tip feature: (N,) float
  mask_tip_float <- mask_tip$to(dtype = torch_float())
  
  # depth feature: (N,) float
  depth_t <- torch_tensor(static$depth, dtype = torch_float())
  
  # -------------------------
  # Build dataset (one graph per simulation)
  # -------------------------
  dataset <- vector("list", n_sims)
  
  for (i in seq_len(n_sims)) {
    # Tip and node values as numeric vectors
    tip_vals  <- as.numeric(X[i, ])  # length Ntip
    node_vals <- as.numeric(Y[i, ])  # length Nnode
    
    # Concatenate into full node vector (tips + internal nodes)
    y_all <- c(tip_vals, node_vals)  # length N
    
    # Observed feature: hide internal nodes by zeroing them
    obs_vec <- y_all
    obs_vec[(Ntip + 1):N] <- 0
    
    # Node feature matrix: (N, 3)
    # [ observed_value_or_0, is_tip, depth ]
    feat <- torch_stack(
      list(
        torch_tensor(obs_vec, dtype = torch_float()),
        mask_tip_float,
        depth_t
      ),
      dim = 2
    )
    
    # Target: full node values, shape (N, 1)
    target <- torch_tensor(y_all, dtype = torch_float())$unsqueeze(2)
    
    dataset[[i]] <- list(
      edges         = static$edge_index,
      edge_weight   = static$edge_weight,
      feat          = feat$contiguous(),
      target        = target$contiguous(),
      mask_tip      = mask_tip,
      mask_internal = mask_internal
    )
  }
  
  return(dataset)
}


library(torch)

#' Simple graph convolution layer (message passing)
#'
#' @param in_dim  Integer, input feature dimension.
#' @param out_dim Integer, output feature dimension.
#' @param activation Torch module constructor (e.g. nn_relu).
#'
#' @details
#' Expects:
#'   x           : (N, in_dim) node feature tensor
#'   edge_index  : (2, E) long tensor with [src; dst] node indices
#'   edge_weight : optional (E,) float tensor with edge weights
GraphConv <- nn_module(
  classname = "GraphConv",
  
  initialize = function(in_dim,
                        out_dim,
                        activation = nn_relu) {
    
    # ---- argument checks ----
    if (in_dim <= 0 || out_dim <= 0) {
      stop("'in_dim' and 'out_dim' must be positive integers.")
    }
    
    self$lin_self <- nn_linear(in_dim, out_dim)
    self$lin_msg  <- nn_linear(in_dim, out_dim)
    self$act      <- activation()
  },
  
  forward = function(x, edge_index, edge_weight = NULL) {
    # x: (N, in_dim)
    # edge_index: (2, E)
    # edge_weight: (E,) or NULL
    
    # Ensure long indices
    src <- edge_index[1, ]$to(dtype = torch_long())
    dst <- edge_index[2, ]$to(dtype = torch_long())
    
    # Message computation on source nodes
    msgs <- self$lin_msg(x[src, ])  # (E, out_dim)
    
    # Optional weighting
    if (!is.null(edge_weight)) {
      w <- edge_weight$unsqueeze(2) # (E, 1)
      msgs <- msgs * w
    }
    
    # Self contribution
    out <- self$lin_self(x)         # (N, out_dim)
    
    # Aggregate messages into destination nodes
    out$index_add_(dim = 1, index = dst, source = msgs)
    
    # Non-linearity
    self$act(out)
  }
)


#' Small GNN with two graph conv layers and an MLP head
#'
#' @param in_dim Integer, input node feature dimension.
#' @param hidden Integer, hidden dimension for graph layers and head.
#'
#' @details
#' Expects node features x: (N, in_dim),
#' returns predictions of shape (N, 1).
GNNSmall <- nn_module(
  classname = "GNNSmall",
  
  initialize = function(in_dim = 3,
                        hidden = 64) {
    
    if (in_dim <= 0 || hidden <= 0) {
      stop("'in_dim' and 'hidden' must be positive integers.")
    }
    
    self$g1 <- GraphConv(in_dim  = in_dim,
                         out_dim = hidden)
    self$g2 <- GraphConv(in_dim  = hidden,
                         out_dim = hidden)
    
    self$head <- nn_sequential(
      nn_linear(hidden, hidden),
      nn_relu(),
      nn_linear(hidden, 1)
    )
  },
  
  forward = function(x, edge_index, edge_weight = NULL) {
    # x: (N, in_dim)
    h1 <- self$g1(x, edge_index, edge_weight)
    h2 <- self$g2(h1, edge_index, edge_weight)
    
    # Simple residual connection
    h <- h1 + h2
    
    # Node-level prediction (N, 1)
    self$head(h)
  }
)



#' Evaluate a cross-tree / cross-process ridge model
#'
#' @param DB_test   A database list (e.g. from simulate_Trait_DataBase) for the
#'                  *test* tree, containing components \code{$train} and
#'                  \code{$val} with \code{$X} and \code{$Y}.
#' @param model_cv  A fitted glmnet (or cv.glmnet) model trained on the
#'                  original tree.
#' @param lambda_opt Numeric, the chosen penalty parameter (e.g. lambda.min).
#' @param label     Character label for printing (e.g. "BM on new tree").
#' @param split     Which split from \code{DB_test} to use: "val" (default) or "train".
#' @param verbose   Logical; if TRUE, print summary to console.
#'
#' @return An invisible list with:
#'   \item{MSE}{Scalar test MSE over all nodes.}
#'   \item{R2}{Vector of R² values per node (trait/column).}
#'   \item{label}{The label used.}
#'   \item{split}{The split used ("train" or "val").}
#'
#' @details
#' This function evaluates how well a ridge model trained on one tree
#' generalizes to a different tree (cross-topology / cross-process).
#' It assumes multivariate responses and uses \code{predict(..., s = lambda_opt)[,,1]}
#' as in glmnet's \code{family = "mgaussian"} case.
eval_cross_tree <- function(DB_test,
                            model_cv,
                            lambda_opt,
                            label = "BM on new tree",
                            split = c("val", "train"),
                            verbose = TRUE) {
  # -------------------------
  # Argument checks
  # -------------------------
  split <- match.arg(split)
  
  if (is.null(DB_test[[split]]) ||
      is.null(DB_test[[split]]$X) ||
      is.null(DB_test[[split]]$Y)) {
    stop(sprintf("'DB_test$%s' must contain components 'X' and 'Y'.", split))
  }
  
  # -------------------------
  # Extract data
  # -------------------------
  Xte <- DB_test[[split]]$X   # sims × tips
  Yte <- DB_test[[split]]$Y   # sims × internal nodes
  
  # -------------------------
  # Predict using model trained on the original tree
  # (glmnet mgaussian: predict -> array [n, p, length(s)])
  # -------------------------
  pred_raw <- predict(model_cv, newx = Xte, s = lambda_opt)
  Yhat_te  <- pred_raw[, , 1, drop = FALSE]
  
  # Drop to matrix in case it keeps 3D shape
  Yhat_te  <- drop(Yhat_te)
  if (is.null(dim(Yhat_te))) {
    Yhat_te <- matrix(Yhat_te, ncol = 1L)
  }
  
  # -------------------------
  # Metrics
  # -------------------------
  mse_te <- mse(Yte, Yhat_te)
  r2_te  <- r2(Yte, Yhat_te)  # R² per column (node)
  
  # -------------------------
  # Optional printing
  # -------------------------
  if (verbose) {
    cat("\nCross-topology / cross-process performance:", label, "\n")
    cat(sprintf("Split used: %s\n", split))
    cat(sprintf("Test MSE: %.4f\n", mse_te))
    
    r2_med <- median(r2_te, na.rm = TRUE)
    r2_q25 <- quantile(r2_te, 0.25, na.rm = TRUE)
    r2_q75 <- quantile(r2_te, 0.75, na.rm = TRUE)
    
    cat(sprintf("Test R² median: %.3f\n", r2_med))
    cat(sprintf("Test R² IQR: [%.3f, %.3f]\n", r2_q25, r2_q75))
  }
  
  invisible(list(
    MSE   = mse_te,
    R2    = r2_te,
    label = label,
    split = split
  ))
}


#' Evaluate cross-tree / cross-process performance of an MLP
#'
#' @param DB_test A database list for the test tree (same structure as training DB),
#'   with components \code{$train$X}, \code{$train$Y}, \code{$val$X}, \code{$val$Y}.
#' @param mlp      A trained torch nn_module (MLP) that expects standardized inputs
#'   and outputs standardized predictions.
#' @param X_mean   Numeric vector of column means for training X (used to scale X).
#' @param X_sd     Numeric vector of column SDs for training X (used to scale X).
#' @param Y_mean   Numeric vector of column means for training Y (used to unscale Y).
#' @param Y_sd     Numeric vector of column SDs for training Y (used to unscale Y).
#' @param label    Character label for printing (e.g. "MLP BM→OU, new tree").
#' @param split    Which split from DB_test to use: "val" (default) or "train".
#' @param device   Torch device for inference (default \code{torch_device("cpu")}).
#' @param verbose  Logical; if TRUE, print summary.
#'
#' @return An invisible list with:
#'   \item{MSE}{Scalar test MSE (original scale).}
#'   \item{R2}{Vector of R² values per output column.}
#'   \item{label}{The label used.}
#'   \item{split}{The split used.}
eval_cross_tree_mlp <- function(DB_test,
                                mlp,
                                X_mean,
                                X_sd,
                                Y_mean,
                                Y_sd,
                                label   = "MLP",
                                split   = c("val", "train"),
                                device  = torch_device("cpu"),
                                verbose = TRUE) {
  # -------------------------
  # Argument checks
  # -------------------------
  split <- match.arg(split)
  
  if (is.null(DB_test[[split]]) ||
      is.null(DB_test[[split]]$X) ||
      is.null(DB_test[[split]]$Y)) {
    stop(sprintf("'DB_test$%s' must contain components 'X' and 'Y'.", split))
  }
  
  Xte <- DB_test[[split]]$X
  Yte <- DB_test[[split]]$Y
  
  if (!is.numeric(X_mean) || !is.numeric(X_sd) ||
      length(X_mean) != ncol(Xte) || length(X_sd) != ncol(Xte)) {
    stop("X_mean and X_sd must be numeric vectors with length ncol(Xte).")
  }
  if (!is.numeric(Y_mean) || !is.numeric(Y_sd) ||
      length(Y_mean) != ncol(Yte) || length(Y_sd) != ncol(Yte)) {
    stop("Y_mean and Y_sd must be numeric vectors with length ncol(Yte).")
  }
  
  # Avoid division by zero
  X_sd_safe <- ifelse(X_sd == 0, 1, X_sd)
  Y_sd_safe <- ifelse(Y_sd == 0, 1, Y_sd)
  
  # -------------------------
  # Helper functions for scaling
  # -------------------------
  scale_X <- function(X) {
    sweep(sweep(X, 2, X_mean, "-"), 2, X_sd_safe, "/")
  }
  
  unscale_Y <- function(Y_std) {
    sweep(sweep(Y_std, 2, Y_sd_safe, "*"), 2, Y_mean, "+")
  }
  
  # -------------------------
  # Standardize inputs using *training* stats
  # -------------------------
  Xte_s <- scale_X(Xte)
  Xte_t <- torch_tensor(Xte_s, dtype = torch_float(), device = device)
  
  # -------------------------
  # Predict in standardized space, then unscale to original Y units
  # -------------------------
  mlp$eval()
  Yhat_std <- NULL
  with_no_grad({
    Yhat_std_t <- mlp(Xte_t)                  # (n_sims, n_nodes_std)
    # Bring back to CPU as a base R matrix
    Yhat_std <- as.matrix(as_array(Yhat_std_t$to(device = device)))
  })
  
  Yhat <- unscale_Y(Yhat_std)
  
  # -------------------------
  # Metrics vs true Y in original scale
  # -------------------------
  mse_te <- mse(Yte, Yhat)
  r2_te  <- r2(Yte, Yhat)  # using the improved r2() we wrote earlier
  
  if (verbose) {
    cat("\n=== Cross-topology / cross-process performance (MLP):", label, "===\n")
    cat(sprintf("Split used: %s\n", split))
    cat(sprintf("Test MSE: %.4f\n", mse_te))
    
    r2_med <- median(r2_te, na.rm = TRUE)
    r2_q25 <- quantile(r2_te, 0.25, na.rm = TRUE)
    r2_q75 <- quantile(r2_te, 0.75, na.rm = TRUE)
    
    cat(sprintf("Test R² median: %.3f\n", r2_med))
    cat(sprintf("Test R² IQR: [%.3f, %.3f]\n", r2_q25, r2_q75))
  }
  
  invisible(list(
    MSE   = mse_te,
    R2    = r2_te,
    label = label,
    split = split
  ))
}



#' Compute GNN performance on a DB (internal nodes only)
#'
#' @param DB_test A database list for the test tree (same structure as training DB),
#'   with components \code{$train$X}, \code{$train$Y}, \code{$val$X}, \code{$val$Y}.
#' @param net     A trained GNN torch nn_module, expecting inputs
#'   \code{(feat, edge_index, edge_weight)} and returning node predictions (N, 1).
#' @param label   Character label for printing (e.g. "GNN BM→OU, new tree").
#' @param split   Which split from \code{DB_test} to evaluate on: "val" (default) or "train".
#' @param device  Torch device for inference (default \code{torch_device("cpu")}).
#' @param verbose Logical; if TRUE, print metrics.
#'
#' @return An invisible list with:
#'   \item{MSE}{Scalar MSE over all internal-node predictions (pooled).}
#'   \item{R2}{Scalar R² over all internal-node predictions (pooled).}
#'   \item{label}{The label used.}
#'   \item{split}{The split used.}
compute_metrics_gnn_DB <- function(DB_test,
                                   net,
                                   label   = "GNN",
                                   split   = c("val", "train"),
                                   device  = torch_device("mps"),
                                   verbose = TRUE) {
  # -------------------------
  # Argument checks
  # -------------------------
  split <- match.arg(split)
  
  if (!is.list(DB_test)) {
    stop("'DB_test' must be a list (e.g. from simulate_Trait_DataBase).")
  }
  if (is.null(DB_test[[split]]) ||
      is.null(DB_test[[split]]$X) ||
      is.null(DB_test[[split]]$Y)) {
    stop(sprintf("'DB_test$%s' must contain components 'X' and 'Y'.", split))
  }
  
  # -------------------------
  # Build graph dataset for given split
  # -------------------------
  dataset <- build_graph_dataset_from_DB(DB_test, split = split)
  if (length(dataset) == 0L) {
    stop("Graph dataset is empty; nothing to evaluate.")
  }
  
  net$eval()
  
  preds_list <- vector("list", length(dataset))
  trues_list <- vector("list", length(dataset))
  
  # -------------------------
  # Forward pass on all graphs (no grad)
  # -------------------------
  with_no_grad({
    for (i in seq_along(dataset)) {
      g <- dataset[[i]]
      
      edges  <- g$edges$to(dtype = torch_long(), device = device)
      ew     <- g$edge_weight$to(device = device)
      feat   <- g$feat$to(device = device)
      target <- g$target$to(device = device)   # (N, 1) on device
      mask_i <- g$mask_internal                # bool tensor on CPU
      
      # Predictions: (N, 1) -> vector
      phat_t <- net(feat, edges, ew)$cpu()$squeeze()
      tvec_t <- target$cpu()$squeeze()
      
      phat <- as_array(phat_t)   # numeric vector length N
      tvec <- as_array(tvec_t)   # numeric vector length N
      
      # Logical mask for internal nodes
      ints <- as_array(mask_i)   # logical vector length N
      
      preds_list[[i]] <- phat[ints]
      trues_list[[i]] <- tvec[ints]
    }
  })
  
  # -------------------------
  # Concatenate all internal-node predictions across simulations
  # -------------------------
  preds <- unlist(preds_list, use.names = FALSE)
  trues <- unlist(trues_list, use.names = FALSE)
  
  if (length(preds) == 0L) {
    stop("No internal-node predictions found; check 'mask_internal'.")
  }
  
  # -------------------------
  # Metrics (pooled over all internal nodes)
  # -------------------------
  mse_all <- mean((trues - preds)^2)
  r2_all  <- 1 - sum((trues - preds)^2) / sum((trues - mean(trues))^2)
  
  if (verbose) {
    cat("\n=== GNN cross-topology / cross-process:", label, "===\n")
    cat(sprintf("Split used: %s\n", split))
    cat(sprintf("Internal-node MSE (pooled): %.4f | AGG_R²: %.3f\n",
                mse_all, r2_all))
  }
  
  invisible(list(
    MSE   = mse_all,
    R2    = r2_all,
    label = label,
    split = split
  ))
}




#' Evaluate ML ancestral reconstruction (fastAnc) on a DB
#'
#' Uses fastAnc (BM likelihood) for each simulation, compares internal-node
#' estimates to the true simulated values in DB.
#'
#' @param DB   Database from simulate_Trait_DataBase().
#' @param split Which split to use: "val" (default) or "train".
#' @param label Character label for printing.
#'
#' @return list(MSE, R2) with node-wise R² (like ridge/MLP).
eval_fastAnc_DB <- function(DB,
                            tree = tree,
                            label = "fastAnc (BM)") {

  
  tree <- tree
  X    <- DB$traitTips   # sims × tips
  Y    <- DB$traitNodes   # sims × internal nodes
  n_sims <- nrow(X)
  
  # Internal node ids as used in DB
  node_ids <- DB$ids      # character vector of node numbers
  
  # Matrix of predictions
  Yhat <- matrix(NA_real_, nrow = n_sims, ncol = ncol(Y))
  colnames(Yhat) <- node_ids
  
  for (i in seq_len(n_sims)) {
    tip_vals <- as.numeric(X[i, ])
    names(tip_vals) <- tree$tip.label
    
    fa <- phytools::fastAnc(tree = tree, x = tip_vals, vars = FALSE, CI = FALSE)
    
    # fa$ace is a named vector of internal node estimates
    # reorder to match DB$ids
    Yhat[i, ] <- fa[node_ids]
  }
  
  mse_val <- mse(Y, Yhat)
  r2_val  <- r2(Y, Yhat)
  
  cat("\n=== Likelihood ASR with fastAnc:", label, "===\n")
  cat(sprintf("Split: traitDB | Sims: %d | Tips: %d | Nodes: %d\n",
               n_sims, DB$Ntip, DB$Nnode))
  cat(sprintf("MSE: %.4f | median R²: %.3f\n",
              mse_val, median(r2_val, na.rm = TRUE)))
  
  invisible(list(MSE = mse_val, R2 = r2_val, Yhat = Yhat))
  
}

#' Compute per-node R² and depth for a given model and process
#'
#' @param DB           Database list from simulate_Trait_DataBase(), containing
#'                     at least \code{$tree} and \code{$val$Y} (or \code{$train$Y}).
#' @param Yhat         Numeric matrix of predicted internal-node values
#'                     (same shape and colnames as DB[[split]]$Y).
#' @param model_name   Character, name of the model (e.g. "Ridge", "MLP", "GNN").
#' @param process_name Character, name of the evolutionary process (e.g. "BM").
#' @param split        Which split of the DB to use for Ytrue: "val" (default) or "train".
#'
#' @return A tibble with columns:
#'   \item{node}{Internal node ID (character).}
#'   \item{depth}{Depth from root for that node (numeric).}
#'   \item{R2}{R² for that node (numeric).}
#'   \item{model}{Model name (character).}
#'   \item{process}{Process name (character).}
compute_nodeR2 <- function(DB,
                           Yhat,
                           model_name,
                           process_name,
                           split = c("val", "train")) {
  split <- match.arg(split)
  
  # -------------------------
  # Basic checks
  # -------------------------
  if (!is.list(DB)) {
    stop("'DB' must be a list (e.g. from simulate_Trait_DataBase()).")
  }
  if (is.null(DB[[split]]) || is.null(DB[[split]]$Y)) {
    stop(sprintf("'DB$%s$Y' must exist and be a matrix of true node values.", split))
  }
  if (is.null(DB$tree)) {
    stop("'DB$tree' must be present to compute node depths.")
  }
  
  Ytrue <- DB[[split]]$Y
  
  if (!is.matrix(Yhat)) {
    Yhat <- as.matrix(Yhat)
  }
  
  if (!all(dim(Ytrue) == dim(Yhat))) {
    stop("Dimensions of 'Yhat' must match DB[[split]]$Y.")
  }
  if (!all(colnames(Ytrue) == colnames(Yhat))) {
    stop("Column names of 'Yhat' must match DB[[split]]$Y (internal node IDs).")
  }
  
  # -------------------------
  # R² per internal node (column-wise)
  # -------------------------
  # If you kept r2_vec(), use that; otherwise use r2() from our metrics.
  r2_per_node <- r2(Ytrue, Yhat)  # returns vector length ncol(Ytrue)
  
  # -------------------------
  # Node depths
  # -------------------------
  tree      <- DB$tree
  depth_all <- node_depths_from_root(tree)  # named by node numbers
  internal_ids <- colnames(Ytrue)          # should correspond to DB$ids
  
  # depth_all is assumed to be a named vector; subset safely
  depth_int <- depth_all[internal_ids]
  
  # -------------------------
  # Return tidy tibble
  # -------------------------
  tibble::tibble(
    node    = internal_ids,
    depth   = as.numeric(depth_int),
    R2      = as.numeric(r2_per_node),
    model   = model_name,
    process = process_name,
    split   = split
  )
}
