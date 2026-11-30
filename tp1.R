# ==================================f============================================
# TP N°3 : L'analyse discriminante avec R - Données Infarctus (Saporta, 1990)
# ==============================================================================

# ------------------------------------------------------------------------------
# 1) Insérer les données dans un data.frame nommé INFARCTUS
# ------------------------------------------------------------------------------
# Remarque : Adaptez le chemin d'accès et le séparateur (sep = "\t", ";", ou ",") 
# selon le format exact de votre fichier de données (ex: infarctus.txt ou .csv).
# On suppose ici que les 7 premières colonnes sont les variables quantitatives 
# (FRCAR, INCAR, INSYS, PRDIA, PAPUL, PVENT, REPUL) et la 8ème colonne est la 
# variable qualitative de classe (nommée ici "PRONO" : 1 = Décès, 2 = Survie).
print("hello")
INFARCTUS <- read.table("infarctus.txt", header = TRUE, sep = "\t", dec = ".")

# Vérification de la structure et des premières lignes du jeu de données
str(INFARCTUS)
head(INFARCTUS)

# S'assurer que la variable de classe (colonne 8) est bien de type facteur (factor)
INFARCTUS$PRONO <- as.factor(INFARCTUS$PRONO)

# Extraction de la matrice des 7 variables quantitatives (X) et de la classe (Y)
X <- as.matrix(INFARCTUS[, 1:7])
Y <- INFARCTUS$PRONO
n <- nrow(X) # Nombre total d'individus (n = 101)


# ------------------------------------------------------------------------------
# 2) Nuages de points deux à deux en distinguant les classes par des couleurs
# ------------------------------------------------------------------------------
# La fonction pairs() trace la matrice des nuages de points de toutes les paires de variables.
# col = c("red", "blue")[Y] attribue une couleur différente à chaque classe.
pairs(X, 
      col = c("red", "blue")[Y], 
      pch = 19, 
      main = "Nuages de points des variables deux à deux (Infarctus)")


# ------------------------------------------------------------------------------
# 3) Calcul de g (centre de gravité), T (var-cov totale) et C (corrélation totale)
# ------------------------------------------------------------------------------
# Centre de gravité global g (vecteur des moyennes de chaque variable)
g <- colMeans(X)
print("Centre de gravité global (g) :")
print(g)

# Matrice des variances-covariances totales T
# Note : En R, cov() divise par (n - 1). En analyse de données (Saporta), on utilise 
# souvent la matrice biaisée (divisée par n) pour vérifier exactement T = W + B.
T_mat <- ((n - 1) / n) * cov(X)
print("Matrice des variances-covariances totales (T) :")
print(T_mat)

# Matrice des corrélations totales C
C_mat <- cor(X)
print("Matrice des corrélations totales (C) :")
print(C_mat)


# ------------------------------------------------------------------------------
# 4) Calcul de g_k, V_k et C_k pour chacune des classes k = 1 et k = 2
# ------------------------------------------------------------------------------
# Séparation des données selon les deux classes (modalités de Y)
classes <- levels(Y)
X1 <- X[Y == classes[1], ]
X2 <- X[Y == classes[2], ]

n1 <- nrow(X1) # Effectif de la classe 1 (ex: 51)
n2 <- nrow(X2) # Effectif de la classe 2 (ex: 50)

# --- Pour la classe k = 1 ---
g1 <- colMeans(X1)
V1 <- ((n1 - 1) / n1) * cov(X1)
C1 <- cor(X1)

print("Classe 1 - Centre de gravité (g1) :") ; print(g1)
print("Classe 1 - Matrice var-cov (V1) :")    ; print(V1)
print("Classe 1 - Matrice corrélation (C1) :") ; print(C1)

# --- Pour la classe k = 2 ---
g2 <- colMeans(X2)
V2 <- ((n2 - 1) / n2) * cov(X2)
C2 <- cor(X2)

print("Classe 2 - Centre de gravité (g2) :") ; print(g2)
print("Classe 2 - Matrice var-cov (V2) :")    ; print(V2)
print("Classe 2 - Matrice corrélation (C2) :") ; print(C2)


# ------------------------------------------------------------------------------
# 5) Matrice des variances inter-classes (B) et pouvoir discriminant
# ------------------------------------------------------------------------------
# Calcul de la matrice des variances inter-classes B :
# Formule : B = (n1/n)*(g1 - g)%*%t(g1 - g) + (n2/n)*(g2 - g)%*%t(g2 - g)
B_mat <- (n1 / n) * ((g1 - g) %*% t(g1 - g)) + 
         (n2 / n) * ((g2 - g) %*% t(g2 - g))

print("Matrice des variances inter-classes (B) :")
print(B_mat)

# (Optionnel) Vérification du théorème de Huygens : T = W + B
W_mat <- (n1 / n) * V1 + (n2 / n) * V2
all.equal(T_mat, W_mat + B_mat) # Doit retourner TRUE

# Pouvoir discriminant de chaque variable (rapport de corrélation eta² = B_ii / T_ii)
# Plus cette valeur est proche de 1, plus la variable sépare bien les deux classes.
pouvoir_disc_var <- diag(B_mat) / diag(T_mat)
print("Pouvoir discriminant par variable (rapport de corrélation) :")
print(sort(pouvoir_disc_var, decreasing = TRUE))

# Pouvoir discriminant global (valeur propre maximale de T^(-1) * B)
# Comme il y a K = 2 classes, il n'y a qu'un seul axe discriminant (K - 1 = 1).
val_propres <- eigen(solve(T_mat) %*% B_mat)$values
pouvoir_disc_global <- Re(val_propres[1]) # Partie réelle de la 1ère valeur propre
print(paste("Pouvoir discriminant global (lambda_1) :", round(pouvoir_disc_global, 4)))


# ------------------------------------------------------------------------------
# 6) Description des fonctionnalités de la fonction lda() du package "MASS"
# ------------------------------------------------------------------------------
# Pour consulter la documentation officielle directement dans R :
library(MASS)
?lda

# Résumé des fonctionnalités principales de lda() :
# - Objectif : Réalise une Analyse Discriminante Linéaire (Linear Discriminant Analysis)
#   pour trouver des combinaisons linéaires de variables qui séparent au mieux les classes.
# - Syntaxe : lda(formula, data, prior, subset, CV = FALSE, ...)
#   * formula : modèle de type Classe ~ Var1 + Var2 + ... (ou Classe ~ . pour tout prendre).
#   * prior   : probabilités a priori des classes (par défaut, proportions observées).
#   * CV      : si TRUE, effectue une validation croisée (Leave-One-Out) pour évaluer
#               le taux de bon classement sans biais.
# - Sorties principales de l'objet retourné :
#   * $prior   : probabilités a priori utilisées.
#   * $means   : centres de gravité (moyennes) par classe.
#   * $scaling : coefficients des fonctions discriminantes linéaires (axes).
#   * $svd     : valeurs singulières donnant le pouvoir séparateur des axes.
# - Utilisation conjointe avec predict() : permet de classer de nouveaux individus
#   et d'obtenir les probabilités a posteriori ($posterior) et les scores ($x).


# ------------------------------------------------------------------------------
# 7) Réaliser une analyse discriminante à l'aide de la fonction lda()
# ------------------------------------------------------------------------------
# Chargement du package MASS
library(MASS)

# Application de la LDA sur le jeu de données INFARCTUS
modele_lda <- lda(PRONO ~ ., data = INFARCTUS)

# Affichage des résultats du modèle (priors, moyennes par groupe, coefficients LD1)
print(modele_lda)

# Prédiction sur les données d'apprentissage
predictions <- predict(modele_lda, newdata = INFARCTUS)

# Matrice de confusion (comparaison classes réelles vs classes prédites)
matrice_confusion <- table(Reel = INFARCTUS$PRONO, Predit = predictions$class)
print("Matrice de confusion (sur échantillon d'apprentissage) :")
print(matrice_confusion)

# Visualisation de la séparation des deux classes sur l'axe discriminant LD1
plot(modele_lda)
```[cite: 1]

*Note : Si la colonne de la variable cible dans votre fichier de données porte un autre nom que `PRONO` (par exemple `CLASSE`, `DECES` ou `Y`), remplacez simplement `PRONO` par le nom exact de cette colonne dans le script.*