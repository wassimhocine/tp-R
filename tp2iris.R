library(MASS)
library(ade4)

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