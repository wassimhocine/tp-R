library(MASS)
library(ade4)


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