# ==============================================================================
# DODO BEAK MORPHOSPACE ANALYSIS
# ==============================
# 0. LIBRARIES
# ==============================

Sys.setenv(RGL_USE_NULL = TRUE)
# Set directory
setwd(dirname(rstudioapi::getActiveDocumentContext()$path))

library(ggplot2)
library(geomorph)
library(tidyverse)
library(abind)
library(dplyr)
library(readr)
library(randomForest)
library(tidyr)


# ==============================
# 1. HELPER FUNCTIONS
# ==============================

# Read a single .fcsv file and return a matrix of x,y,z coordinates
read_fcsv <- function(file) {
  df <- read.csv(file, skip = 3)
  as.matrix(df[, 2:4])
}

# Read a single .fcsv file and flatten to a vector (for raw PCA)
read_fcsv_flat <- function(file) {
  df <- read.csv(file, skip = 3, header = TRUE)
  coords <- apply(df[, 2:4], 2, as.numeric)
  as.vector(t(coords))
}

# Read all .fcsv files in a folder and return the mean landmark configuration
read_dodo <- function(folder) {
  files <- list.files(folder, pattern = "\\.fcsv$", full.names = TRUE)
  landmarks_list <- lapply(files, read_fcsv)
  n_landmarks <- nrow(landmarks_list[[1]])
  n_specimens <- length(landmarks_list)
  arr <- array(NA, dim = c(n_landmarks, 3, n_specimens))
  for (i in 1:n_specimens) {
    arr[, , i] <- landmarks_list[[i]]
  }
  apply(arr, c(1, 2), mean)
}

# Compute zoom limits for a set of x,y coordinates
zoom_limits <- function(x, y, padding = 0.02) {
  list(
    xlim = range(x) + c(-padding, padding),
    ylim = range(y) + c(-padding, padding)
  )
}

# Dark color palette for species plots
dark_palette <- c(
  "#7a2f2f", "#2f4b7c", "#006d5b",
  "#2b8c3e", "#54278f", "#000000"
)


# ==============================================================================
# PART A: INTER-OBSERVER RELIABILITY
# ==============================================================================

# ---- A1. Copenhagen specimen — raw PCA of observer landmarks ----

cph_files <- list.files("Data/CPH", pattern = "\\.fcsv$", full.names = TRUE)
print(cph_files)
cph_matrix <- do.call(rbind, lapply(cph_files, read_fcsv_flat))
rownames(cph_matrix) <- tools::file_path_sans_ext(basename(cph_files))

cph_pca <- prcomp(cph_matrix, scale. = TRUE)
cph_scores <- as.data.frame(cph_pca$x)
cph_scores$observer <- rownames(cph_scores)

# Map filenames to clean observer names
# NOTE: these keys must match the actual filenames exactly!
cph_labels <- c(
  "CPHmergedMarkupsNodeLorenzo"      = "Lorenzo",
  "mergedMarkupsNode Koda"           = "Koda",
  "mergedMarkupsNodeDavid"           = "David",
  "mergedMarkupsNode.mrk-4 Sverrir"  = "Sverrir",
  "NewNHMDmergedAmelia"              = "Amelia",
  "NHMD - mergedAmalie"              = "Amalie",
  "NHMDMetteFinalmergedMarkupsNode"  = "Mette"
)
cph_scores$observer <- cph_labels[cph_scores$observer]

cph_var <- summary(cph_pca)$importance[2, ]

ggplot(cph_scores, aes(PC1, PC2, color = observer)) +
  geom_point(size = 3) +
  scale_color_brewer(palette = "Dark2") +
  theme_classic() +
  labs(
    title = "PCA of Landmark Placement CPH",
    x = paste0("PC1 (", round(cph_var[1] * 100, 1), "%)"),
    y = paste0("PC2 (", round(cph_var[2] * 100, 1), "%)"),
    color = "Observer"
  )


# ---- A2. Oxford specimen — raw PCA of observer landmarks ----

oxf_files <- list.files("Data/Oxford", pattern = "\\.fcsv$", full.names = TRUE)

oxf_matrix <- do.call(rbind, lapply(oxf_files, read_fcsv_flat))
rownames(oxf_matrix) <- tools::file_path_sans_ext(basename(oxf_files))

oxf_pca <- prcomp(oxf_matrix, scale. = TRUE)
oxf_scores <- as.data.frame(oxf_pca$x)
oxf_scores$observer <- rownames(oxf_scores)

oxf_labels <- c(
  "mergedMarkupsNode.mrk-5Koda"      = "Koda",
  "mergedMarkupsNode.mrk-6Sverrir"   = "Sverrir",
  "OXFDavidFinalmergedMarkupsNode"   = "David",
  "OXFMettemergedMarkupsNode"        = "Mette",
  "OxfordDodoAmeliaMerged"           = "Amelia",
  "OXFmergedMarkupsNodeAMALIE"       = "Amalie",
  "OXFORDmergedMarkupsNodeLorenzo"   = "Lorenzo"
)
oxf_scores$observer <- oxf_labels[oxf_scores$observer]

oxf_var <- summary(oxf_pca)$importance[2, ]

ggplot(oxf_scores, aes(PC1, PC2, color = observer)) +
  geom_point(size = 3) +
  scale_color_brewer(palette = "Dark2") +
  theme_classic() +
  labs(
    title = "PCA of Landmark Placement Oxford",
    x = paste0("PC1 (", round(oxf_var[1] * 100, 1), "%)"),
    y = paste0("PC2 (", round(oxf_var[2] * 100, 1), "%)"),
    color = "Observer"
  )


# ---- A3. Oxford specimen — Procrustes distances between observers ----

oxf_landmarks_list <- lapply(oxf_files, read_fcsv)
n_lm <- nrow(oxf_landmarks_list[[1]])
n_obs <- length(oxf_landmarks_list)

oxf_array <- array(NA, dim = c(n_lm, 3, n_obs))
for (i in 1:n_obs) oxf_array[, , i] <- oxf_landmarks_list[[i]]

oxf_observer_names <- c("Koda", "Sverrir", "David", "Mette", "Amelia", "Amalie", "Lorenzo")

oxf_gpa <- gpagen(oxf_array, print.progress = FALSE)
oxf_dist <- as.matrix(dist(two.d.array(oxf_gpa$coords)))
rownames(oxf_dist) <- oxf_observer_names
colnames(oxf_dist) <- oxf_observer_names

cat("\n=== Pairwise Procrustes distances (Oxford) ===\n")
print(round(oxf_dist, 4))


# ==============================================================================
# PART B: LOAD DATA AND BUILD COMBINED DATASET
# ==============================================================================

# ---- B1. Load MarkMyBird TPS data ----

bird_landmarks <- readland.tps(
  "Data/MacrobirdBeakLandmarks_all.tps",
  specID = "ID"
)

# Remove the extra (79th) landmark to match Dodo's 78
bird_landmarks <- bird_landmarks[1:78, , ]

# ---- B2. Load Dodo mean landmarks ----

dodo_cph    <- read_dodo("Data/CPH")
dodo_oxford <- read_dodo("Data/Oxford")

# ---- B3. Combine into one array ----

combined_array <- abind(
  bird_landmarks,
  array(dodo_cph, dim = c(dim(dodo_cph), 1)),
  array(dodo_oxford, dim = c(dim(dodo_oxford), 1)),
  along = 3
)

specimen_names <- c(
  dimnames(bird_landmarks)[[3]],
  "Dodo_CPH",
  "Dodo_Oxford"
)

# ---- B4. GPA on combined dataset ----

gpa <- gpagen(combined_array, print.progress = FALSE)
coords <- two.d.array(gpa$coords)

# ---- B5. PCA on combined dataset ----

pca <- prcomp(coords)
scores <- as.data.frame(pca$x)
scores$Species <- specimen_names
scores$Type <- ifelse(
  scores$Species %in% c("Dodo_CPH", "Dodo_Oxford"),
  scores$Species,
  "Bird"
)
var_explained <- summary(pca)$importance[2, ]

# ---- B6. Load AVONET data ----

avonet <- read.csv(
  "Data/AVONET Supplementary dataset 1-2.csv",
  sep = ";",
  stringsAsFactors = FALSE
)

avonet_trophic <- avonet[, c("Species3", "Trophic.Niche")]
names(avonet_trophic) <- c("Species_name", "Trophic")

avonet_level <- avonet[, c("Species3", "Trophic.Level")]
names(avonet_level) <- c("Species_name", "TrophicLevel")

avonet_family <- avonet[, c("Species3", "Family3")]
names(avonet_family) <- c("Species_join", "Family")

# ---- B7. Join trophic niche to scores ----

scores$Species_name <- sapply(scores$Species, function(x) {
  parts <- strsplit(x, "_")[[1]]
  paste(parts[1], parts[2])
})

scores <- left_join(scores, avonet_trophic, by = "Species_name")
scores$Trophic[scores$Species %in% c("Dodo_CPH", "Dodo_Oxford")] <- "Dodo"


# ==============================================================================
# PART C: FULL AVIAN MORPHOSPACE
# ==============================================================================

# ---- C1. Full PCA plot ----

ggplot(scores, aes(PC1, PC2, color = Type)) +
  geom_point(data = subset(scores, Type == "Bird"), size = 1, alpha = 0.4) +
  geom_point(data = subset(scores, Type != "Bird"), size = 3) +
  theme_classic() +
  labs(
    title = "Beak Shape PCA (MarkMyBird dataset)",
    x = paste0("PC1 (", round(var_explained[1] * 100, 1), "%)"),
    y = paste0("PC2 (", round(var_explained[2] * 100, 1), "%)"),
    color = "Group"
  )

# ---- C2. Find 5 closest species (species-level means in PC1-PC2) ----

species_scores <- scores %>%
  filter(Type == "Bird") %>%
  mutate(
    Genus = sub("_.*", "", Species),
    Species_ep = sub("^[^_]+_([^_]+).*", "\\1", Species),
    Species_clean = paste(Genus, Species_ep)
  ) %>%
  group_by(Species_clean) %>%
  summarise(PC1 = mean(PC1), PC2 = mean(PC2), .groups = "drop")

dodo_CPH_scores <- scores %>% filter(Species == "Dodo_CPH") %>% select(PC1, PC2)
dodo_Oxf_scores <- scores %>% filter(Species == "Dodo_Oxford") %>% select(PC1, PC2)

closest_CPH_species <- species_scores %>%
  mutate(distance = sqrt((PC1 - dodo_CPH_scores$PC1)^2 + (PC2 - dodo_CPH_scores$PC2)^2)) %>%
  arrange(distance) %>%
  slice(1:5)

closest_Oxf_species <- species_scores %>%
  mutate(distance = sqrt((PC1 - dodo_Oxf_scores$PC1)^2 + (PC2 - dodo_Oxf_scores$PC2)^2)) %>%
  arrange(distance) %>%
  slice(1:5)

cat("\n=== 5 closest species to Copenhagen Dodo (PC1-PC2) ===\n")
print(closest_CPH_species)

cat("\n=== 5 closest species to Oxford Dodo (PC1-PC2) ===\n")
print(closest_Oxf_species)

# ---- C3. Zoom plots ----

plot_CPH <- bind_rows(
  closest_CPH_species %>% mutate(LegendName = Species_clean),
  tibble(PC1 = dodo_CPH_scores$PC1, PC2 = dodo_CPH_scores$PC2, LegendName = "Dodo CPH")
)

plot_Oxford <- bind_rows(
  closest_Oxf_species %>% mutate(LegendName = Species_clean),
  tibble(PC1 = dodo_Oxf_scores$PC1, PC2 = dodo_Oxf_scores$PC2, LegendName = "Dodo Oxford")
)

zoom_CPH <- zoom_limits(plot_CPH$PC1, plot_CPH$PC2)
zoom_Oxf <- zoom_limits(plot_Oxford$PC1, plot_Oxford$PC2)

# CPH zoom plot
species_cph <- setdiff(unique(plot_CPH$LegendName), "Dodo CPH")
color_map_cph <- c(setNames(dark_palette[1:length(species_cph)], species_cph), "Dodo CPH" = "red")

ggplot(plot_CPH, aes(PC1, PC2, color = LegendName)) +
  geom_point(size = 4) +
  coord_cartesian(xlim = zoom_CPH$xlim, ylim = zoom_CPH$ylim) +
  scale_color_manual(values = color_map_cph) +
  theme_classic() +
  labs(title = "Closest Birds to Dodo (Copenhagen specimen)", x = "PC1", y = "PC2", color = "Species")

# Oxford zoom plot
species_ox <- setdiff(unique(plot_Oxford$LegendName), "Dodo Oxford")
color_map_ox <- c(setNames(dark_palette[1:length(species_ox)], species_ox), "Dodo Oxford" = "red")

ggplot(plot_Oxford, aes(PC1, PC2, color = LegendName)) +
  geom_point(size = 4) +
  coord_cartesian(xlim = zoom_Oxf$xlim, ylim = zoom_Oxf$ylim) +
  scale_color_manual(values = color_map_ox) +
  theme_classic() +
  labs(title = "Closest Birds to Dodo (Oxford specimen)", x = "PC1", y = "PC2", color = "Species")


# ==============================================================================
# PART D: COLUMBIDAE COMPARISON
# ==============================================================================

pigeon_genera <- c(
  "Columba", "Ducula", "Ptilinopus", "Geotrygon", "Goura",
  "Treron", "Columbina", "Patagioenas", "Macropygia",
  "Leptotila", "Phaps", "Geopelia", "Chalcophaps",
  "Alectroenas", "Caloenas", "Didunculus"
)

is_pigeon <- sapply(specimen_names, function(x) strsplit(x, "_")[[1]][1] %in% pigeon_genera)
is_dodo <- specimen_names %in% c("Dodo_CPH", "Dodo_Oxford")
keep_col <- is_pigeon | is_dodo

col_coords <- two.d.array(gpa$coords[, , keep_col])
col_species <- specimen_names[keep_col]

col_pca <- prcomp(col_coords)
col_scores <- as.data.frame(col_pca$x)
col_scores$Species <- col_species
col_scores$Type <- ifelse(col_scores$Species %in% c("Dodo_CPH", "Dodo_Oxford"), col_scores$Species, "Columbidae")
col_var <- summary(col_pca)$importance[2, ]

# ---- D1. Mahalanobis distance ----

pigeon_scores <- col_scores %>% filter(Type == "Columbidae")
dodo_col_scores <- col_scores %>% filter(Type != "Columbidae")

centroid <- colMeans(pigeon_scores[, c("PC1", "PC2")])
cov_matrix <- cov(pigeon_scores[, c("PC1", "PC2")])

dodo_mahal <- mahalanobis(dodo_col_scores[, c("PC1", "PC2")], centroid, cov_matrix)
p_vals <- pchisq(dodo_mahal, df = 2, lower.tail = FALSE)

cat("\n=== Mahalanobis distances ===\n")
cat("Copenhagen D² =", round(dodo_mahal[1], 2), " p =", round(p_vals[1], 4), "\n")
cat("Oxford     D² =", round(dodo_mahal[2], 2), " p =", round(p_vals[2], 4), "\n")

# ---- D2. Columbidae PCA plot with 99% ellipse ----

ggplot(col_scores, aes(PC1, PC2, color = Type)) +
  geom_point(data = subset(col_scores, Type == "Columbidae"), size = 1, alpha = 0.5) +
  stat_ellipse(data = subset(col_scores, Type == "Columbidae"),
               level = 0.99, color = "black", linewidth = 0.3, linetype = "dashed", show.legend = FALSE) +
  geom_point(data = subset(col_scores, Type != "Columbidae"), size = 2) +
  scale_color_manual(values = c("Columbidae" = "grey70", "Dodo_CPH" = "red", "Dodo_Oxford" = "blue")) +
  theme_classic() +
  labs(
    title = "Dodo vs Columbidae Beak Morphospace",
    subtitle = "Black dashed ellipse = 99% confidence interval of Columbidae",
    x = paste0("PC1 (", round(col_var[1] * 100, 1), "%)"),
    y = paste0("PC2 (", round(col_var[2] * 100, 1), "%)"),
    color = "Group"
  )

# ---- D3. 20 nearest Columbidae (PC1-PC10) ----

axes10 <- paste0("PC", 1:10)

find_closest_pigeons <- function(dodo_row) {
  distances <- sqrt(rowSums((pigeon_scores[, axes10] - as.numeric(dodo_row[axes10]))^2))
  pigeon_scores %>% mutate(distance = distances) %>% arrange(distance) %>% slice(1:20)
}

cat("\n=== 20 closest Columbidae to Copenhagen Dodo ===\n")
print(find_closest_pigeons(dodo_col_scores[1, ])[, c("Species", "distance")])

cat("\n=== 20 closest Columbidae to Oxford Dodo ===\n")
print(find_closest_pigeons(dodo_col_scores[2, ])[, c("Species", "distance")])


# ==============================================================================
# PART E: TROPHIC NICHE ANALYSIS
# ==============================================================================

# ---- E1. Trophic niche PCA plot (simple) ----

ggplot(scores, aes(PC1, PC2, color = Trophic)) +
  geom_point(data = subset(scores, Trophic != "Dodo"), size = 1.2, alpha = 0.5) +
  geom_point(data = subset(scores, Trophic == "Dodo"), shape = 21, fill = "white",
             color = "black", size = 1, stroke = 1.2) +
  theme_classic() +
  labs(
    title = "Beak Morphospace Colored by Trophic Niche",
    subtitle = "Dodo specimens shown in white",
    x = paste0("PC1 (", round(var_explained[1] * 100, 1), "%)"),
    y = paste0("PC2 (", round(var_explained[2] * 100, 1), "%)"),
    color = "Trophic niche"
  )

# ---- E2. Trophic niche PCA with 95% ellipses ----

ggplot(scores, aes(PC1, PC2, color = Trophic, fill = Trophic)) +
  geom_point(data = subset(scores, Trophic != "Dodo"), alpha = 0.25, size = 1) +
  stat_ellipse(data = subset(scores, Trophic != "Dodo"), aes(group = Trophic),
               geom = "polygon", alpha = 0.15, color = NA) +
  stat_ellipse(data = subset(scores, Trophic != "Dodo"), aes(group = Trophic), linewidth = 1.1) +
  geom_point(data = subset(scores, Trophic == "Dodo"), shape = 21, fill = "white",
             color = "black", size = 1, stroke = 1.4) +
  theme_classic() +
  labs(
    title = "Beak Morphospace by Trophic Niche",
    subtitle = "Ellipses show 95% trophic niche shape space",
    x = paste0("PC1 (", round(var_explained[1] * 100, 1), "%)"),
    y = paste0("PC2 (", round(var_explained[2] * 100, 1), "%)")
  )

# ---- E3. Procrustes ANOVA ----

keep_birds <- scores$Trophic != "Dodo"
coords_test <- gpa$coords[, , keep_birds]
trophic_factor <- factor(scores$Trophic[keep_birds])

set.seed(42)
fit <- procD.lm(coords_test ~ trophic_factor, iter = 250)
cat("\n=== Procrustes ANOVA ===\n")
summary(fit)

pw <- pairwise(fit, groups = trophic_factor)
cat("\n=== Pairwise comparisons ===\n")
summary(pw)


# ==============================================================================
# PART F: RANDOM FOREST TROPHIC NICHE PREDICTION
# ==============================================================================

pc_cols <- paste0("PC", 1:10)

train <- scores %>% filter(Trophic != "Dodo")
dodo_rf <- scores %>% filter(Trophic == "Dodo")
train$Trophic <- as.factor(train$Trophic)

set.seed(42)
rf_model <- randomForest(
  x = train[, pc_cols],
  y = train$Trophic,
  ntree = 500,
  importance = TRUE
)

# Predict each specimen
pred_dodo <- predict(rf_model, newdata = dodo_rf[, pc_cols], type = "prob")
cat("\n=== RF trophic niche predictions (%) ===\n")
print(round(pred_dodo * 100, 2))

# Average of both predictions
pred_mean <- (pred_dodo[1, ] + pred_dodo[2, ]) / 2
cat("\n=== Mean of CPH and Oxford RF predictions (%) ===\n")
print(round(pred_mean * 100, 2))

# Plot
prob_df <- as.data.frame(pred_dodo)
prob_df$Specimen <- c("Dodo_CPH", "Dodo_Oxford")
prob_long <- pivot_longer(prob_df, -Specimen, names_to = "Trophic", values_to = "Probability")
prob_long$Probability <- prob_long$Probability * 100

ggplot(prob_long, aes(Trophic, Probability, fill = Specimen)) +
  geom_bar(stat = "identity", position = "dodge") +
  coord_flip() +
  theme_classic() +
  labs(title = "Predicted trophic niche of the dodo", x = "Trophic niche", y = "Probability (%)")


# ==============================================================================
# PART G: CLOSEST FAMILIES (PC1-PC5)
# ==============================================================================

# Prepare species-level scores
family_scores <- scores %>%
  filter(Type == "Bird") %>%
  mutate(Species_join = gsub("_", " ", sapply(Species, function(x) {
    p <- strsplit(x, "_")[[1]]
    paste(p[1], p[2])
  })))

family_scores <- left_join(family_scores, avonet_family, by = "Species_join")

pc5 <- paste0("PC", 1:5)
family_scores[pc5] <- lapply(family_scores[pc5], as.numeric)
family_scores <- family_scores %>% filter(if_all(all_of(pc5), ~ !is.na(.)))

dodo1_vec <- as.numeric(scores[scores$Species == "Dodo_CPH", pc5])
dodo2_vec <- as.numeric(scores[scores$Species == "Dodo_Oxford", pc5])

bird_mat <- as.matrix(family_scores[, pc5])

family_scores$dist_CPH <- sqrt(rowSums(sweep(bird_mat, 2, dodo1_vec)^2))
family_scores$dist_Oxford <- sqrt(rowSums(sweep(bird_mat, 2, dodo2_vec)^2))

top_fam_CPH <- family_scores %>%
  filter(!is.na(Family)) %>%
  group_by(Family) %>%
  summarise(mean_distance = mean(dist_CPH), n = n(), .groups = "drop") %>%
  arrange(mean_distance) %>%
  slice_head(n = 5) %>%
  mutate(Dodo = "CPH")

top_fam_Oxf <- family_scores %>%
  filter(!is.na(Family)) %>%
  group_by(Family) %>%
  summarise(mean_distance = mean(dist_Oxford), n = n(), .groups = "drop") %>%
  arrange(mean_distance) %>%
  slice_head(n = 5) %>%
  mutate(Dodo = "Oxford")

top_combined <- bind_rows(top_fam_CPH, top_fam_Oxf)

ggplot(top_combined, aes(x = reorder(Family, mean_distance), y = mean_distance, fill = Dodo)) +
  geom_bar(stat = "identity", position = "dodge") +
  coord_flip() +
  theme_classic() +
  labs(
    title = "Bird families most similar to the dodo beak",
    subtitle = "Morphospace distance using PCA (PC1-PC5)",
    x = "Family",
    y = "Average distance to dodo"
  )


# ==============================================================================
# PART H: SLICERMORPH EXPORT (optional — uncomment to run)
# ==============================================================================

# library(SlicerMorphR)
#
# closest_rows <- match(closest_CPH_species$Species_clean,
#                       gsub("_", " ", scores$Species))
# closest_landmarks <- combined_array[, , closest_rows]
# dimnames(closest_landmarks)[[3]] <- closest_CPH_species$Species_clean
#
# gpa_closest <- gpagen(closest_landmarks, print.progress = FALSE)
# pca_closest <- gm.prcomp(gpa_closest$coords)
#
# dir.create("Output", showWarnings = FALSE)
#
# specimens <- dimnames(gpa_closest$coords)[[3]]
# for (i in seq_along(specimens)) {
#   SlicerMorphR::coords2slicermorph(
#     gpa_closest$coords[, , i],
#     file = paste0("Output/", specimens[i], ".mrk.json")
#   )
# }
#
# write.table(pca_closest$sdev^2, "Output/eigenvalues.csv",
#             row.names = FALSE, col.names = FALSE, sep = ",")
# write.csv(mshape(gpa_closest$coords), "Output/meanShape.csv", row.names = FALSE)
# write.table(gpa_closest$Csize, "Output/outputData.csv",
#             row.names = FALSE, col.names = FALSE, sep = ",")
