# CoGEM

CoGEM identifies phenotype-associated gene modules using a communicability-guided random forest. This R workflow selects genes on a training set and assesses the selected module on a held-out test set.

## Overview

1. Split samples into stratified training (70%) and test (30%) sets.
2. Build a degree-normalized PPI communicability matrix and train the CoGEM forest.
3. Estimate gene importance by OOB permutation loss and calibrate it against shadow data.
4. Fit a module-only forest on the training set and evaluate it on the test set using Brier loss and phenotype permutations.

## Requirements

The script uses R and loads the following packages.

~~~r
library(OmnipathR)
library(readr)
library(dplyr)
~~~

For a new installation, for example,

~~~r
install.packages(c("BiocManager", "readr", "dplyr"))
BiocManager::install("OmnipathR")
~~~

The script calls `OmnipathR::bioplex_all(unique=TRUE)` to retrieve BioPlex interactions. An internet connection may be required.

## Input Data

Place the following files in the R working directory.

- `EXPRESSION.csv`: numeric expression matrix with a header containing gene symbols. Rows are samples and columns are genes. Do not include a sample ID column as an expression column.
- `Phenotype.csv`: a header and one column of binary labels (`0` or `1`). Rows must be in the same sample order as `EXPRESSION.csv`.

Gene symbols should match BioPlex symbols. Each phenotype class needs at least two samples. The script checks row counts and label values, but does not verify sample identity or alignment.

## Run

Save the R script as `sampleR_CoGEM_TrTs_70_30.R` alongside the input files, or use its actual path.

~~~r
it <- 1
source("sampleR_CoGEM_TrTs_70_30.R")
~~~

`it` controls random seeds and defaults to `1` if absent. Change it to repeat the split and analysis with a different seed.

## Step-by-Step Usage

The blocks below follow the R script in order.

### Step 1. Parameters, Input and Training/Test Split

The split is stratified by phenotype. Constant genes are removed using training data, and both sets are standardized using training means and standard deviations. The default forest and calibration settings are `ntree=199`, `B=199`, `Omega=199`, `mtry=10`, `kC=50`, `max_depth=8`, `min_leaf=5`, and `alpha=0.01`.

~~~r
# CoGEM analysis: communicability-guided random forest and module testing.
# Set `it` to a run index before execution; it is used in random seeds.
if (!exists("it", inherits=FALSE)) it <- 1L

##################################################################################################
##################### 1. Parameters and input data
##################################################################################################
library(OmnipathR)
library(readr)
library(dplyr)

ntree <- 199              # Number of trees in each forest.
B <- 199                   # Number of shadow replicates for gene-level p-values.
Omega <- 199               # Number of phenotype permutations for the module p-value.
mtry <- 10                 # Number of candidate genes considered at each node.
kC <- 50                  # Maximum number of communicability-linked candidates per gene.
max_depth <- 8;            # Maximum tree depth.
min_leaf <- 5;             # Minimum samples allowed in each child node.
alpha <- 0.01              # Gene-selection cutoff applied to p_gene.

# Retrieve BioPlex protein-protein interactions via OmniPathR.
PPI0 <- OmnipathR::bioplex_all(unique=TRUE)

# Keep unique gene pairs.
PPI <- unique(data.frame(
  gene1=PPI0$SymbolA,
  gene2=PPI0$SymbolB
))

# Inputs: samples x genes, with gene symbols in the expression header.
# Phenotype.csv contains one 0/1 label per row, in the same sample order.
X_raw_all <- as.matrix(read.table("EXPRESSION.csv", sep=",", header=TRUE, check.names=FALSE))
storage.mode(X_raw_all) <- "double"
y_all <- as.numeric(read.table("Phenotype.csv", sep=",", header=TRUE)[, 1])

stopifnot(nrow(X_raw_all) == length(y_all), all(is.finite(X_raw_all)),
          all(y_all %in% c(0, 1)), min(table(factor(y_all, levels=0:1))) >= 2L)

# Stratified 70:30 split. Only training labels are used for gene selection.
set.seed(10000 + it)
train_id <- unlist(lapply(split(seq_along(y_all), y_all), function(ii) {
  ii[sample.int(length(ii), floor(0.7 * length(ii)))]
}), use.names=FALSE)
test_id <- setdiff(seq_along(y_all), train_id)
y_true <- y_all[train_id]
y_test <- y_all[test_id]

# Remove constant genes and estimate scaling parameters on training samples only.
X_raw_train <- X_raw_all[train_id, , drop=FALSE]
X_raw_test <- X_raw_all[test_id, , drop=FALSE]
train_mean <- colMeans(X_raw_train)
train_sd <- apply(X_raw_train, 2, sd)
keep <- is.finite(train_sd) & train_sd > 0
if (!any(keep)) stop("No nonconstant training genes remain.")
train_mean <- train_mean[keep]
train_sd <- train_sd[keep]
X <- sweep(sweep(X_raw_train[, keep, drop=FALSE], 2, train_mean, "-"), 2, train_sd, "/")
X_test <- sweep(sweep(X_raw_test[, keep, drop=FALSE], 2, train_mean, "-"), 2, train_sd, "/")

Mgenes <- colnames(X)
p <- ncol(X)
mtry <- min(mtry, p)
kC <- min(kC, max(0, p - 1))
~~~

### Step 2. Network and Communicability

The script restricts BioPlex to the retained genes, constructs an undirected adjacency matrix, and computes the matrix exponential of its degree-normalized form. The top `kC` communicability values define feature-sampling weights for each gene.

~~~r
##################################################################################################
##################### 2. Network and communicability
##################################################################################################
# Restrict the interaction network to genes in the expression matrix.
PPI_M <- PPI[
  complete.cases(PPI) &
  PPI$gene1 %in% Mgenes &
  PPI$gene2 %in% Mgenes &
  PPI$gene1 != PPI$gene2,
]

PPI_M <- unique(PPI_M[,c("gene1","gene2")])

# Build an undirected adjacency matrix.
A <- matrix(0,p,p,dimnames=list(Mgenes,Mgenes))

if (nrow(PPI_M) > 0) {
  i <- match(PPI_M$gene1,Mgenes)
  j <- match(PPI_M$gene2,Mgenes)
  A[cbind(i,j)] <- 1
  A[cbind(j,i)] <- 1
}

diag(A) <- 0

# Degree matrix.
degree <- rowSums(A)
D <- diag(degree)

# Degree-normalized adjacency matrix.
D_inv_sqrt <- diag(ifelse(degree > 0, 1/sqrt(degree), 0))
A_tilde <- D_inv_sqrt %*% A %*% D_inv_sqrt

# Compute the matrix exponential.
eig <- eigen(A_tilde, symmetric=TRUE)
K <- sweep(eig$vectors, 2, exp(eig$values), "*") %*% t(eig$vectors)

# Remove self-communicability.
C <- K
diag(C) <- 0
C[C < 0 & abs(C) < 1e-12] <- 0
dimnames(C) <- list(Mgenes, Mgenes)


# Construct feature-sampling probabilities.
P <- matrix(0, p, p, dimnames=list(Mgenes, Mgenes))

for (i in seq_len(p)) {

  available <- setdiff(seq_len(p), i)

  candidate <- available[
    order(C[i,available], decreasing=TRUE)
  ]

  candidate <- head(candidate, kC)
  denominator <- sum(C[i,candidate])

  if (denominator > 0) {
    P[i,candidate] <- C[i,candidate]/denominator
  }
}
~~~

### Step 3. Communicability-Guided Random Forest

Bootstrap trees are grown on the training set. Root candidates are sampled uniformly; subsequent candidates are sampled using the parent gene’s communicability weights. Splits maximize Gini gain. The OOB classification table and Brier loss here refer to the training forest.

~~~r
##################################################################################################
##################### 3. Communicability-guided random forest
##################################################################################################
y<-y_true
best_split <- function(j,id) {
  x <- X[id,j]; yy <- y[id]; o <- order(x)
  x <- x[o]; yy <- yy[o]; n <- length(yy)

  cut_id <- which(diff(x) > 0)
  cut_id <- cut_id[cut_id >= min_leaf & n-cut_id >= min_leaf]
  if (length(cut_id) == 0) return(NULL)

  left_n <- cut_id
  right_n <- n-cut_id
  left_1 <- cumsum(yy)[cut_id]
  right_1 <- sum(yy)-left_1

  parent_gini <- 2*mean(yy)*(1-mean(yy))
  left_gini <- 2*(left_1/left_n)*(1-left_1/left_n)
  right_gini <- 2*(right_1/right_n)*(1-right_1/right_n)

  gain <- parent_gini-
    (left_n/n)*left_gini-
    (right_n/n)*right_gini

  k <- cut_id[which.max(gain)]
  list(cut=(x[k]+x[k+1])/2,gain=max(gain))
}

grow_tree <- function(id,parent=NA,used=integer(),depth=0) {
  node_prob <- mean(y[id])
  available <- setdiff(seq_len(p),used)

  if (depth >= max_depth ||
      length(id) < 2*min_leaf ||
      node_prob %in% c(0,1) ||
      length(available) == 0) {
    return(list(leaf=TRUE,prob=node_prob))
  }

  if (is.na(parent)) {
    size <- min(mtry,length(available))
    candidate <- available[
      sample.int(length(available),size)
    ]
  } else {
    weight <- P[parent,available]
    eligible <- available[weight > 0]
    weight <- weight[weight > 0]

    if (length(eligible) == 0) {
      return(list(leaf=TRUE,prob=node_prob))
    }

    size <- min(mtry,length(eligible))
    candidate <- eligible[
      sample.int(
        length(eligible),
        size,
        replace=FALSE,
        prob=weight
      )
    ]
  }

  result <- lapply(
    candidate,
    function(j) best_split(j,id)
  )

  gain <- sapply(
    result,
    function(z) if (is.null(z)) -Inf else z$gain
  )

  if (all(!is.finite(gain)) || max(gain) <= 0) {
    return(list(leaf=TRUE,prob=node_prob))
  }

  q <- which.max(gain)
  split_gene <- candidate[q]
  split_cut <- result[[q]]$cut

  left_id <- id[X[id,split_gene] <= split_cut]
  right_id <- id[X[id,split_gene] > split_cut]

  list(
    leaf=FALSE,
    split=split_gene,
    gene=Mgenes[split_gene],
    cut=split_cut,
    left=grow_tree(
      left_id,
      parent=split_gene,
      used=c(used,split_gene),
      depth=depth+1
    ),
    right=grow_tree(
      right_id,
      parent=split_gene,
      used=c(used,split_gene),
      depth=depth+1
    )
  )
}

predict_tree <- function(tree,Xnew) {
  pred <- numeric(nrow(Xnew))

  walk <- function(node,id) {
    if (length(id) == 0) return(NULL)

    if (node$leaf) {
      pred[id] <<- node$prob
    } else {
      left <- Xnew[id,node$split] <= node$cut
      walk(node$left,id[left])
      walk(node$right,id[!left])
    }
  }

  walk(tree,seq_len(nrow(Xnew)))
  pred
}

# Fit the forest using bootstrap samples.
n <- nrow(X)
trees <- vector("list",ntree)
OOB <- vector("list",ntree)

for (t in seq_len(ntree)) {
  bootstrap_id <- sample(
    seq_len(n),
    size=n,
    replace=TRUE
  )

  OOB[[t]] <- setdiff(
    seq_len(n),
    unique(bootstrap_id)
  )

  trees[[t]] <- grow_tree(
    id=bootstrap_id,
    parent=NA,
    used=integer(),
    depth=0
  )

  if (t %% 10 == 0) {
    message("Tree ",t,"/",ntree)
  }
}

CoGEM_forest <- list(
  trees=trees,
  OOB=OOB,
  genes=Mgenes
)

# Compute full-forest predictions.
tree_prob <- sapply(
  CoGEM_forest$trees,
  function(tree) predict_tree(tree,X)
)

forest_prob <- rowMeans(tree_prob)
forest_class <- ifelse(forest_prob >= 0.5,1,0)

# Compute out-of-bag (OOB) predictions.
OOB_sum <- numeric(n)
OOB_count <- numeric(n)

for (t in seq_len(ntree)) {
  id <- CoGEM_forest$OOB[[t]]

  if (length(id) > 0) {
    OOB_sum[id] <- OOB_sum[id]+
      predict_tree(
        CoGEM_forest$trees[[t]],
        X[id,,drop=FALSE]
      )

    OOB_count[id] <- OOB_count[id]+1
  }
}

OOB_prob <- OOB_sum/OOB_count
OOB_prob[OOB_count == 0] <- NA
OOB_class <- ifelse(OOB_prob >= 0.5,1,0)

# Summarize OOB classification and prediction loss.
print(
  table(
    Observed=y,
    Predicted=OOB_class
  )
)

OOB_Brier <- mean(
  (y-OOB_prob)^2,
  na.rm=TRUE
)

cat("Number of trees:",length(CoGEM_forest$trees),"\n")
cat("OOB Brier loss:",OOB_Brier,"\n")
~~~

### Step 4. Observed Gene Importance

For each tree, a gene used in a split is permuted among OOB samples. Its increase in Brier loss is averaged across trees.

~~~r
##################################################################################################
##################### 4. Observed gene importance
##################################################################################################
# Return genes used for splitting in a tree.
tree_genes <- function(node) {
  if (node$leaf) return(integer())

  unique(
    c(
      node$split,
      tree_genes(node$left),
      tree_genes(node$right)
    )
  )
}


I_obs <- numeric(p)
names(I_obs) <- Mgenes

for (t in seq_len(ntree)) {
  id <- CoGEM_forest$OOB[[t]]

  if (length(id) < 2) next

  tree <- CoGEM_forest$trees[[t]]
  X_OOB <- X[id,,drop=FALSE]
  y_OOB <- y[id]

  # OOB loss before permutation.
  original_prob <- predict_tree(tree,X_OOB)
  original_loss <- mean((y_OOB-original_prob)^2)

  # Evaluate genes used for splitting in this tree.
  used_in_tree <- tree_genes(tree)

  for (j in used_in_tree) {
    X_perm <- X_OOB

    # Permute gene j among OOB samples.
    X_perm[,j] <- sample(X_perm[,j])

    permuted_prob <- predict_tree(tree,X_perm)
    permuted_loss <- mean((y_OOB-permuted_prob)^2)

    I_obs[j] <- I_obs[j]+
      (permuted_loss-original_loss)
  }
}

# Average importance across trees.
I_obs <- I_obs/ntree

gene_importance <- data.frame(
  gene=Mgenes,
  importance=I_obs
)

gene_importance <- gene_importance[
  order(gene_importance$importance,decreasing=TRUE),
]

print(head(gene_importance,20))
~~~

### Step 5. Shadow-Calibrated Gene Identification

Each shadow matrix independently permutes the training expression values of each gene. Shadow forests provide gene-matched empirical p-values. The script also computes BH-adjusted `q_gene`, while module selection uses the nominal criterion `p_gene < alpha`.

~~~r
##################################################################################################
##################### 5. Shadow-calibrated gene identification
##################################################################################################
X_original <- X

I_null <- matrix(
  0,
  nrow=p,
  ncol=B,
  dimnames=list(Mgenes,paste0("Shadow_",seq_len(B)))
)

for (b in seq_len(B)) {

  set.seed(1000+b+it)

  # Permute each gene independently to create a shadow matrix.
  X_shadow <- sapply(
    seq_len(p),
    function(j) {
      X_original[sample.int(nrow(X_original)),j]
    }
  )

  X_shadow <- as.matrix(X_shadow)
  colnames(X_shadow) <- Mgenes

  # The tree functions use the global expression matrix X.
  # Temporarily set X to the shadow matrix.
  X <- X_shadow

  shadow_trees <- vector("list",ntree)
  shadow_OOB <- vector("list",ntree)

  # Fit a forest to the shadow matrix.
  for (t in seq_len(ntree)) {

    bootstrap_id <- sample(
      seq_len(n),
      size=n,
      replace=TRUE
    )

    shadow_OOB[[t]] <- setdiff(
      seq_len(n),
      unique(bootstrap_id)
    )

    shadow_trees[[t]] <- grow_tree(
      id=bootstrap_id,
      parent=NA,
      used=integer(),
      depth=0
    )
  }

  # Compute gene importance for shadow replicate b.
  I_b <- numeric(p)

  for (t in seq_len(ntree)) {

    id <- shadow_OOB[[t]]

    if (length(id) < 2) next

    tree <- shadow_trees[[t]]
    X_OOB <- X_shadow[id,,drop=FALSE]
    y_OOB <- y[id]

    # OOB loss before permutation.
    original_prob <- predict_tree(tree,X_OOB)
    original_loss <- mean(
      (y_OOB-original_prob)^2
    )

    used_in_tree <- tree_genes(tree)

    for (j in used_in_tree) {

      X_perm <- X_OOB

      # Permute shadow gene j among OOB samples.
      X_perm[,j] <- sample(X_perm[,j])

      permuted_prob <- predict_tree(
        tree,
        X_perm
      )

      permuted_loss <- mean(
        (y_OOB-permuted_prob)^2
      )

      I_b[j] <- I_b[j]+
        (permuted_loss-original_loss)
    }
  }

  # Average importance across trees.
  I_null[,b] <- I_b/ntree

  if (b %% 10 == 0 || b == B) {
    message("Shadow replicate ",b,"/",B)
  }
}

# Restore the original expression matrix.
X <- X_original

# Compute gene-matched empirical p-values.
p_gene <- (
  1+rowSums(I_null >= I_obs)
)/(B+1)

# Benjamini–Hochberg adjusted gene-level p-values.
q_gene <- p.adjust(p_gene, method="BH")
cat("Number of selected gene:", sum(p_gene < alpha), "\n")
~~~

### Step 6. Independent Test-Set Module Assessment

A module-only forest is fitted on training data. The test statistic is the reduction in test Brier loss relative to the training phenotype prevalence. Only test labels are permuted; the selected genes, fitted forest, and test predictions stay fixed. If no genes are selected, `p_module` is set to 1.

~~~r
##################################################################################################
##################### 6. Module-level phenotype association test
##################################################################################################
# Define the selected module.
candidate_genes <- Mgenes[p_gene < alpha]
module_id <- match(candidate_genes,Mgenes)
module_id <- module_id[!is.na(module_id)]

# Fit a forest using the current global phenotype vector y.
make_forest <- function(seed) {
  set.seed(seed)

  trees <- vector("list",ntree)
  OOB <- vector("list",ntree)

  for (t in seq_len(ntree)) {
    bootstrap_id <- sample.int(
      n,n,replace=TRUE
    )

    OOB[[t]] <- setdiff(
      seq_len(n),
      unique(bootstrap_id)
    )

    trees[[t]] <- grow_tree(
      bootstrap_id,
      parent=NA,
      used=integer(),
      depth=0
    )
  }

  list(
    trees=trees,
    OOB=OOB,
    genes=Mgenes
  )
}

# Independent test-set assessment of the selected module.
# Keep the full training objects available after fitting the module-only forest.
if (length(module_id) == 0L) {
  Q_obs <- NA_real_
  p_module <- 1
  cat("No genes passed the selection threshold; module p-value set to 1.\n")
} else {
  X_full <- X
  P_full <- P
  Mgenes_full <- Mgenes
  p_full <- p
  mtry_full <- mtry

  X <- X_full[, module_id, drop=FALSE]
  X_test_module <- X_test[, module_id, drop=FALSE]
  P <- P_full[module_id, module_id, drop=FALSE]
  Mgenes <- Mgenes_full[module_id]
  p <- ncol(X)
  mtry <- max(1L, min(mtry_full, p))
  y <- y_true
  module_forest <- make_forest(seed=9000 + it)

  # Each tree predicts held-out samples; average across trees.
  pred_mat <- vapply(module_forest$trees,
                     function(tree) predict_tree(tree, X_test_module),
                     numeric(nrow(X_test_module)))
  pred_test <- rowMeans(pred_mat)
  null_prob <- mean(y_true)
  Q_obs <- mean((y_test - null_prob)^2) - mean((y_test - pred_test)^2)

  # Permute held-out labels only; keep the module and predictions fixed.
  set.seed(20000 + it)
  Q_null <- replicate(Omega, {
    y_perm <- sample(y_test)
    mean((y_perm - null_prob)^2) - mean((y_perm - pred_test)^2)
  })
  p_module <- (1 + sum(Q_null >= Q_obs)) / (Omega + 1)

  X <- X_full
  P <- P_full
  Mgenes <- Mgenes_full
  p <- p_full
  mtry <- mtry_full
}

cat("Training samples:", length(train_id), " Test samples:", length(test_id), "\n")
cat("Module size:", length(candidate_genes), "\n")
cat("Observed test-set statistic:", Q_obs, "\n")
cat("Test-set module p-value:", p_module, "\n")
~~~

## Expected Output

The console reports training OOB results, the highest-importance genes, sample counts, module size, the observed test statistic `Q_obs`, and `p_module`. Objects including `gene_importance`, `p_gene`, `q_gene`, `candidate_genes`, `X_test`, and `y_test` remain in the R environment. `Q_null` and `module_forest` are created when a nonempty module is selected. The script does not write result files.

## Notes

- `B` controls gene-level p-value resolution and `Omega` controls module-level p-value resolution. The minimum attainable values are `1/(B+1)` and `1/(Omega+1)`, respectively.
- Larger values increase computation time. The nominal gene-level threshold and BH-adjusted values serve different purposes in this implementation.
- The held-out test labels are used for the module test after selection and fitting. The permutation test assumes labels are exchangeable under the null.
