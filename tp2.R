library(MASS)
library(ade4)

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


# ==============================================================================
# IV. ÉTUDE DES EXEMPLES CONCRETS : IRIS
# ==============================================================================
data(iris)

# a. Description statistique et graphique
summary(iris)
aggregate(. ~ Species, data = iris, FUN = mean)
pairs(iris[, 1:4], col = as.numeric(iris$Species), pch = 19)

# b. Réalisation de l'AFD
lda_iris <- lda(Species ~ ., data = iris)
dis_iris <- discrimin(dudi.pca(iris[, 1:4], scannf = FALSE, nf = 4), iris$Species, scannf = FALSE, nf = 2)

# c. Évaluer l'intérêt de l'AFD (part de variance inter-classes expliquée)
lda_iris$svd^2 / sum(lda_iris$svd^2) # LD1 explique ~99.1% -> AFD très pertinente

# d. Significativité de la différence entre populations (H0 : égalité des moyennes)
# Hypothèses : indépendance, normalité multivariée par classe, homoscédasticité
summary(manova(as.matrix(iris[, 1:4]) ~ Species, data = iris), test = "Wilks")

# e. Nombre d'axes discriminants significatifs (max = min(p, K-1) = 2)
randtest(dis_iris, nrepet = 999)

# f. Meilleure fonction discriminante (LD1)
lda_iris$scaling[, 1]

# g. Projection des centres de gravité avec lda et discrimin
grav_iris_lda <- predict(lda_iris, newdata = as.data.frame(lda_iris$means))$x
grav_iris_lda
dis_iris$gc

# h. Affichage des projections
plot(dis_iris)
pred_iris <- predict(lda_iris)
plot(pred_iris$x[, 1], pred_iris$x[, 2], col = as.numeric(iris$Species), pch = 19,
     xlab = "LD1", ylab = "LD2", main = "Projections Iris (lda)")
points(grav_iris_lda[, 1], grav_iris_lda[, 2], col = 1:3, pch = 8, cex = 2)

# i. Qualité du classement (Resubstitution et Validation croisée LOO)
table(Reel = iris$Species, Predit = pred_iris$class)
lda_iris_cv <- lda(Species ~ ., data = iris, CV = TRUE)
mat_iris_cv <- table(Reel = iris$Species, Predit = lda_iris_cv$class)
mat_iris_cv
1 - sum(diag(mat_iris_cv)) / nrow(iris) # Taux d'erreur en CV


# ==============================================================================
# IV. ÉTUDE DES EXEMPLES CONCRETS : CHAZEB
# ==============================================================================
data(chazeb)
df_cz <- data.frame(chazeb$tab, classe = chazeb$cla)

# a. Description statistique et graphique
summary(df_cz)
aggregate(. ~ classe, data = df_cz, FUN = mean)
pairs(chazeb$tab, col = as.numeric(chazeb$cla), pch = 19)

# b. Réalisation de l'AFD (K = 2 classes => 1 seul axe discriminant)
lda_cz <- lda(classe ~ ., data = df_cz)
dis_cz <- discrimin(dudi.pca(chazeb$tab, scannf = FALSE, nf = 6), chazeb$cla, scannf = FALSE, nf = 1)

# c. Évaluer l'intérêt de l'AFD (100% sur l'unique axe)
dis_cz$eig

# d. Significativité de la différence entre populations (Test de Wilks)
summary(manova(as.matrix(chazeb$tab) ~ chazeb$cla), test = "Wilks")

# e. Nombre d'axes discriminants significatifs (max = min(6, 2-1) = 1)
randtest(dis_cz, nrepet = 999)

# f. Meilleure (et unique) fonction discriminante
lda_cz$scaling

# g. Projection des centres de gravité avec lda et discrimin
predict(lda_cz, newdata = as.data.frame(lda_cz$means))$x
dis_cz$gc

# h. Affichage des projections
plot(lda_cz)
plot(dis_cz)

# i. Qualité du classement (Validation croisée LOO)
lda_cz_cv <- lda(classe ~ ., data = df_cz, CV = TRUE)
mat_cz_cv <- table(Reel = chazeb$cla, Predit = lda_cz_cv$class)
mat_cz_cv
1 - sum(diag(mat_cz_cv)) / nrow(df_cz) # Taux d'erreur en CV