
library(MASS)
library(ade4)


# ==============================================================================
# IV. ÉTUDE DES EXEMPLES CONCRETS : CHAZEB
# ==============================================================================

data(chazeb)
df_cz <- data.frame(chazeb$tab, classe = chazeb$cla)

# a. Description statistique et graphique
cat("\n========== A. DESCRIPTION STATISTIQUE ==========\n")

print(summary(df_cz))

cat("\n--- Moyennes par classe ---\n")
print(aggregate(. ~ classe, data = df_cz, FUN = mean))

pairs(chazeb$tab, col = as.numeric(chazeb$cla), pch = 19)


# b. Réalisation de l'AFD (K = 2 classes => 1 seul axe discriminant)
cat("\n========== B. REALISATION DE L'AFD ==========\n")

lda_cz <- lda(classe ~ ., data = df_cz)
dis_cz <- discrimin(dudi.pca(chazeb$tab, scannf = FALSE, nf = 6),
                    chazeb$cla, scannf = FALSE, nf = 1)

print(lda_cz)
print(dis_cz)


# c. Évaluer l'intérêt de l'AFD (100% sur l'unique axe)
cat("\n========== C. VALEURS PROPRES ==========\n")

print(dis_cz$eig)


# d. Significativité de la différence entre populations (Test de Wilks)
cat("\n========== D. TEST DE WILKS ==========\n")

print(summary(manova(as.matrix(chazeb$tab) ~ chazeb$cla),
               test = "Wilks"))


# e. Nombre d'axes discriminants significatifs (max = min(6, 2-1) = 1)
cat("\n========== E. TEST DE PERMUTATION ==========\n")

test_cz <- randtest(dis_cz, nrepet = 999)
print(test_cz)


# f. Meilleure (et unique) fonction discriminante
cat("\n========== F. FONCTION DISCRIMINANTE ==========\n")

print(lda_cz$scaling)


# g. Projection des centres de gravité avec lda et discrimin
cat("\n========== G. CENTRES DE GRAVITE ==========\n")

print(predict(lda_cz, newdata = as.data.frame(lda_cz$means))$x)

print(dis_cz$gc)


# h. Affichage des projections
cat("\n========== H. REPRESENTATIONS GRAPHIQUES ==========\n")

plot(lda_cz)
plot(dis_cz)


# i. Qualité du classement (Validation croisée LOO)
cat("\n========== I. VALIDATION CROISEE LOO ==========\n")

lda_cz_cv <- lda(classe ~ ., data = df_cz, CV = TRUE)

mat_cz_cv <- table(Reel = chazeb$cla, Predit = lda_cz_cv$class)

print(mat_cz_cv)

cat("\nTaux d'erreur en validation croisée :\n")
print(1 - sum(diag(mat_cz_cv)) / nrow(df_cz))
