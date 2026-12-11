# A small 1-D convolutional neural network written in base R.
#
# Written from scratch (forward pass, back-propagation, gradient descent) so that every step is
# visible and the project needs nothing outside R. The fingerprint enters as a
# sequence of 43 analytes in family order; each convolution filter reads an analyte
# together with its neighbours.
#
# Layers: [conv1d -> ReLU] x n_conv -> max-pool(2) -> flatten ->
#         dense -> ReLU -> dense -> softmax

im2col <- function(A, k) {
  n <- dim(A)[1]; L <- dim(A)[2]; C <- dim(A)[3]; p <- (k - 1) %/% 2
  P <- matrix(0, n * L, C * k)
  for (j in seq_len(k)) {
    idx <- seq_len(L) + (j - p - 1); ok <- idx >= 1 & idx <= L
    S <- array(0, c(n, L, C)); S[, ok, ] <- A[, idx[ok], , drop = FALSE]
    P[, ((j - 1) * C + 1):(j * C)] <- matrix(S, n * L, C)
  }
  P
}

col2im <- function(dP, dims, k) {
  n <- dims[1]; L <- dims[2]; C <- dims[3]; p <- (k - 1) %/% 2
  dA <- array(0, dims)
  for (j in seq_len(k)) {
    idx <- seq_len(L) + (j - p - 1); ok <- idx >= 1 & idx <= L
    B <- array(dP[, ((j - 1) * C + 1):(j * C)], c(n, L, C))
    dA[, idx[ok], ] <- dA[, idx[ok], , drop = FALSE] + B[, ok, , drop = FALSE]
  }
  dA
}

he <- function(fan_in, r, c) matrix(rnorm(r * c, sd = sqrt(2 / fan_in)), r, c)

cnn_init <- function(n_in, n_out, convs = list(c(16, 3)), hidden = 32, seed = 1) {
  set.seed(seed)
  P <- list(); C <- 1
  for (i in seq_along(convs)) {
    f <- convs[[i]][1]; k <- convs[[i]][2]
    P[[paste0("W", i)]] <- he(C * k, C * k, f)
    P[[paste0("b", i)]] <- matrix(0, 1, f)
    C <- f
  }
  flat <- (n_in %/% 2) * C
  P$Wd <- he(flat, flat, hidden); P$bd <- matrix(0, 1, hidden)
  P$Wo <- he(hidden, hidden, n_out); P$bo <- matrix(0, 1, n_out)
  list(P = P, convs = convs, n_in = n_in, n_out = n_out)
}

cnn_forward <- function(net, X, train = FALSE, dropout = 0.3) {
  n <- nrow(X); L <- ncol(X)
  A <- array(X, c(n, L, 1)); cache <- list()
  for (i in seq_along(net$convs)) {
    k <- net$convs[[i]][2]; f <- net$convs[[i]][1]
    Pm <- im2col(A, k)
    Z <- sweep(Pm %*% net$P[[paste0("W", i)]], 2, net$P[[paste0("b", i)]], "+")
    cache[[i]] <- list(Pm = Pm, Z = Z, dims = dim(A), k = k)
    A <- array(pmax(Z, 0), c(n, L, f))
  }
  Lp <- L %/% 2; f <- dim(A)[3]
  a1 <- A[, 2 * seq_len(Lp) - 1, , drop = FALSE]; a2 <- A[, 2 * seq_len(Lp), , drop = FALSE]
  mask <- a1 >= a2
  H <- matrix(ifelse(mask, a1, a2), n, Lp * f)
  drop <- if (train && dropout > 0) matrix(rbinom(length(H), 1, 1 - dropout) / (1 - dropout), n) else 1
  Hd <- H * drop
  Zd <- sweep(Hd %*% net$P$Wd, 2, net$P$bd, "+"); Ad <- pmax(Zd, 0)
  Zo <- sweep(Ad %*% net$P$Wo, 2, net$P$bo, "+")
  Zo <- Zo - apply(Zo, 1, max)
  prob <- exp(Zo); prob <- prob / rowSums(prob)
  list(prob = prob, cache = cache, mask = mask, poolA = dim(A), H = H, drop = drop,
       Hd = Hd, Zd = Zd, Ad = Ad)
}

cnn_backward <- function(net, fw, Y, w) {
  # Y one-hot (n x K); w per-sample weights summing to 1
  G <- list()
  dZo <- (fw$prob - Y) * w
  G$Wo <- t(fw$Ad) %*% dZo; G$bo <- matrix(colSums(dZo), 1)
  dAd <- dZo %*% t(net$P$Wo); dZd <- dAd * (fw$Zd > 0)
  G$Wd <- t(fw$Hd) %*% dZd; G$bd <- matrix(colSums(dZd), 1)
  dH <- (dZd %*% t(net$P$Wd)) * fw$drop
  n <- fw$poolA[1]; L <- fw$poolA[2]; f <- fw$poolA[3]; Lp <- L %/% 2
  dHa <- array(dH, c(n, Lp, f))
  dA <- array(0, c(n, L, f))
  dA[, 2 * seq_len(Lp) - 1, ] <- dHa * fw$mask
  dA[, 2 * seq_len(Lp), ] <- dHa * (!fw$mask)
  for (i in rev(seq_along(net$convs))) {
    cc <- fw$cache[[i]]
    dZ <- matrix(dA, n * L, dim(dA)[3]) * (cc$Z > 0)
    G[[paste0("W", i)]] <- t(cc$Pm) %*% dZ
    G[[paste0("b", i)]] <- matrix(colSums(dZ), 1)
    if (i > 1) dA <- col2im(dZ %*% t(net$P[[paste0("W", i)]]), cc$dims, cc$k)
  }
  G
}

cnn_fit <- function(X, y, convs = list(c(16, 3)), hidden = 32, epochs = 300, lr = 0.1,
                    val_frac = 0.2, seed = 1) {
  # Plain gradient descent (new weight = old weight - learning rate x gradient) on the
  # cross-entropy loss. A fifth of the training samples is held back as a validation
  # set, and the weights from the epoch with the lowest validation loss are kept
  # (early stopping).
  classes <- sort(unique(y)); K <- length(classes)
  yi <- match(y, classes); Y <- diag(K)[yi, , drop = FALSE]
  set.seed(seed + 500)
  va <- unlist(lapply(split(seq_along(yi), yi), function(i) sample(i, max(1, round(val_frac * length(i))))))
  tr <- setdiff(seq_along(yi), va)
  net <- cnn_init(ncol(X), K, convs, hidden, seed)
  w <- rep(1 / length(tr), length(tr))
  xent <- function(net, i) {
    p <- cnn_forward(net, X[i, , drop = FALSE])$prob
    -mean(log(rowSums(p * Y[i, , drop = FALSE]) + 1e-12))
  }
  loss <- val <- numeric(epochs); best <- Inf; best_P <- net$P; best_e <- 0
  for (e in seq_len(epochs)) {
    fw <- cnn_forward(net, X[tr, , drop = FALSE], train = FALSE)
    loss[e] <- -mean(log(rowSums(fw$prob * Y[tr, , drop = FALSE]) + 1e-12))
    G <- cnn_backward(net, fw, Y[tr, , drop = FALSE], w)
    for (nm in names(net$P)) net$P[[nm]] <- net$P[[nm]] - lr * G[[nm]]
    val[e] <- xent(net, va)
    if (val[e] < best) { best <- val[e]; best_P <- net$P; best_e <- e }
  }
  net$P <- best_P
  net$classes <- classes; net$loss <- loss; net$val_loss <- val; net$best_epoch <- best_e
  net
}

cnn_predict <- function(net, X) {
  p <- cnn_forward(net, X, train = FALSE)$prob
  colnames(p) <- net$classes
  p
}

cnn_gradient_check <- function() {
  # finite-difference check of the back-propagation on a tiny random problem
  set.seed(3)
  X <- matrix(rnorm(6 * 10), 6); y <- rep(c("a", "b"), 3)
  net <- cnn_init(10, 2, list(c(3, 3), c(2, 3)), hidden = 4, seed = 2)
  Y <- diag(2)[match(y, c("a", "b")), ]; w <- rep(1 / 6, 6)
  lossf <- function(net) { p <- cnn_forward(net, X)$prob; -sum(w * log(rowSums(p * Y))) }
  G <- cnn_backward(net, cnn_forward(net, X), Y, w)
  worst <- 0
  for (nm in names(net$P)) for (j in seq_along(net$P[[nm]])) {
    h <- 1e-5; a <- net; b <- net
    a$P[[nm]][j] <- a$P[[nm]][j] + h; b$P[[nm]][j] <- b$P[[nm]][j] - h
    num <- (lossf(a) - lossf(b)) / (2 * h)
    worst <- max(worst, abs(num - G[[nm]][j]) / max(1e-8, abs(num) + abs(G[[nm]][j])))
  }
  worst
}
