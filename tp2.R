

# ==============================================================================
# TP N°4 : AFD D'UN EXEMPLE AVEC 3 CLASSES ET 3 VARIABLES
# ==============================================================================

Y <- matrix(c(7, 26, 84,
              9, 28, 84,
              8, 27, 81,
              10, 23, 81,
              11, 25, 80,
              12, 24, 79,
              13, 29, 78), nrow = 7, ncol = 3, byrow = TRUE)
colnames(Y) <- c("Y1", "Y2", "Y3")
T_classe <- factor(c(1, 1, 2, 2, 3, 3, 3))
n <- nrow(Y)
K <- nlevels(T_classe)

# 1. Calculs manuels
# Données centrées et matrice de variance totale V
g <- colMeans(Y)
Yc <- scale(Y, center = TRUE, scale = FALSE)
V <- (1 / n) * t(Yc) %*% Yc

# Barycentres des classes et matrice de variance inter-classes B
G <- as.matrix(aggregate(Y, by = list(T_classe), FUN = mean)[, -1])
nk <- as.numeric(table(T_classe))
pk <- nk / n
Gc <- sweep(G, 2, g, "-")
B <- t(Gc) %*% diag(pk) %*% Gc

# Matrice de variance intra-classes W et vérification V = B + W
W <- matrix(0, ncol(Y), ncol(Y))
for (k in 1:K) {
  Ykc <- sweep(Y[T_classe == k, , drop = FALSE], 2, G[k, ], "-")
  W <- W + pk[k] * (1 / nk[k]) * t(Ykc) %*% Ykc
}
round(V - (B + W), 10) # Vérification (matrice nulle)

# Diagonalisation de W^(-1) * B
eig <- eigen(solve(W) %*% B)
val_propres <- Re(eig$values)
vec_propres <- Re(eig$vectors)

# Normalisation W-orthonormée des 2 premiers vecteurs propres
U <- vec_propres[, 1:2]
for (j in 1:2) {
  U[, j] <- U[, j] / sqrt(as.numeric(t(U[, j]) %*% W %*% U[, j]))
}

# Projections des individus sur les 2 premiers axes et graphique
C_ind <- Yc %*% U
C_grav <- Gc %*% U
plot(C_ind[, 1], C_ind[, 2], col = as.numeric(T_classe), pch = 19,
     xlab = "Axe 1", ylab = "Axe 2", main = "AFD manuelle (3 classes)")
points(C_grav[, 1], C_grav[, 2], col = 1:K, pch = 8, cex = 2)
text(C_ind[, 1], C_ind[, 2], labels = 1:n, pos = 3)
# Commentaire : L'axe 1 sépare nettement les 3 classes (plus de 95% d'inertie).

# 2. Comparaison avec lda() de MASS
df <- data.frame(Y, T = T_classe)
res_lda <- lda(T ~ Y1 + Y2 + Y3, data = df)
proj_lda <- predict(res_lda)$x

# Comparaison : lda() utilise W sans biais (facteur sqrt((n-K)/n))
U * sqrt((n - K) / n)
res_lda$scaling





