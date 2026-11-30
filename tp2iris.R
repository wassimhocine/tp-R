
library(MASS)
library(ade4)

# ==============================================================================
# IV. ÉTUDE DES EXEMPLES CONCRETS : IRIS
# ==============================================================================

data(iris)

# a. Description statistique et graphique
cat("\n========== A. DESCRIPTION STATISTIQUE ==========\n")

print(summary(iris))

cat("\n--- Moyennes par espèce ---\n")
print(aggregate(. ~ Species, data = iris, FUN = mean))

pairs(iris[, 1:4], col = as.numeric(iris$Species), pch = 19)


# b. Réalisation de l'AFD
cat("\n========== B. REALISATION DE L'AFD ==========\n")

lda_iris <- lda(Species ~ ., data = iris)

dis_iris <- discrimin(
  dudi.pca(iris[, 1:4], scannf = FALSE, nf = 4),
  iris$Species,
  scannf = FALSE,
  nf = 2
)

print(lda_iris)
print(dis_iris)


# c. Évaluer l'intérêt de l'AFD (part de variance inter-classes expliquée)
cat("\n========== C. PART DE VARIANCE EXPLIQUEE ==========\n")

print(lda_iris$svd^2 / sum(lda_iris$svd^2))


# d. Significativité de la différence entre populations (H0 : égalité des moyennes)
cat("\n========== D. TEST DE WILKS ==========\n")

print(summary(
  manova(as.matrix(iris[, 1:4]) ~ Species, data = iris),
  test = "Wilks"
))


# e. Nombre d'axes discriminants significatifs (max = min(p, K-1) = 2)
cat("\n========== E. TEST DE PERMUTATION ==========\n")

test_iris <- randtest(dis_iris, nrepet = 999)
print(test_iris)


# f. Meilleure fonction discriminante (LD1)
cat("\n========== F. FONCTION DISCRIMINANTE LD1 ==========\n")

print(lda_iris$scaling[, 1])


# g. Projection des centres de gravité avec lda et discrimin
cat("\n========== G. CENTRES DE GRAVITE ==========\n")

grav_iris_lda <- predict(
  lda_iris,
  newdata = as.data.frame(lda_iris$means)
)$x

cat("\n--- Centres de gravité avec lda ---\n")
print(grav_iris_lda)

cat("\n--- Centres de gravité avec discrimin ---\n")
print(dis_iris$gc)


# h. Affichage des projections
cat("\n========== H. REPRESENTATIONS GRAPHIQUES ==========\n")

plot(dis_iris)

pred_iris <- predict(lda_iris)

plot(pred_iris$x[, 1], pred_iris$x[, 2],
     col = as.numeric(iris$Species),
     pch = 19,
     xlab = "LD1",
     ylab = "LD2",
     main = "Projections Iris (lda)")

points(grav_iris_lda[, 1], grav_iris_lda[, 2],
       col = 1:3, pch = 8, cex = 2)


# i. Qualité du classement (Resubstitution et Validation croisée LOO)
cat("\n========== I. QUALITE DU CLASSEMENT ==========\n")

cat("\n--- Matrice de confusion (Resubstitution) ---\n")

print(table(
  Reel = iris$Species,
  Predit = pred_iris$class
))

lda_iris_cv <- lda(Species ~ ., data = iris, CV = TRUE)

mat_iris_cv <- table(
  Reel = iris$Species,
  Predit = lda_iris_cv$class
)

cat("\n--- Matrice de confusion (Validation croisée LOO) ---\n")

print(mat_iris_cv)

cat("\n--- Taux d'erreur en validation croisée ---\n")

print(1 - sum(diag(mat_iris_cv)) / nrow(iris))

cat("\n========== FIN DE L'ANALYSE AFD IRIS ==========\n")
