library(dplyr)
library(terra)
library(sf)
library(tidyterra)
library(igraph)

args <- commandArgs(trailingOnly = TRUE)
biome_id <- as.numeric(args[1])

if (Sys.info()["sysname"] == "Windows") {
  lud11 <- "L:"
} else {
  lud11 <- "/lud11"
}

biome_def <- "olson"

dir_dat <- file.path(lud11, "poppman", "data", "bir", "dat", "lud11")
dir_imeb <- file.path(dir_dat, "biomes", biome_def, "intermediate_data")

if (biome_def == "olson") {
  biomes <- terra::vect(
    file.path(lud11, "poppman/data/bir/dat/lud11/shp/olson_ecoregions/biomes.shp")
  )
} else {
  stop("Biome input file not defined.")
}

biomes$ID <- 1:nrow(biomes)
biomes_sub <- dplyr::filter(biomes, BIOME == biome_id)

dist_mat <- biomes_sub %>%
  sf::st_as_sf() %>%
  sf::st_distance() %>%
  as.matrix() %>%
  units::drop_units()

# Get areas
areas <- terra::expanse(biomes_sub, unit = "m")

# Compute connectedness of each patch (distance-weighted area of neighbour patches)
alphas <- c(
  0.50 / 1e8,
  0.75 / 1e8,
  1.00 / 1e8,
  1.25 / 1e8,
  0.50 / 1e7,
  0.75 / 1e7,
  1.00 / 1e7,
  1.25 / 1e7,
  0.50 / 1e6,
  0.67 / 1e6,
  0.75 / 1e6,
  1.00 / 1e6,
  2.50 / 1e6,
  5.00 / 1e6,
  7.50 / 1e6,
  1.00 / 1e5
)

halbdist_min <- -log(0.5) / max(alphas)
halbdist_max <- -log(0.5) / min(alphas)

cat(
  "\n Contribution of 50 % at discances of",
  round(halbdist_min / 1e3), "to",
  round(halbdist_max / 1e3), "km."
  )

# Compute distance-weighted area of neighbouring patches
get_connectedness <- function(alpha) {
  sapply(
    seq_along(areas),
    function(i) {
      sum(areas[-i] * exp(-dist_mat[i, -i] * alpha))
    }
  )
}

# Compute connectedness with various values for alpha
connectedness <- sapply(alphas, get_connectedness) %>%
  as.data.frame()

names(connectedness) <- paste0(
  "connectedness_alpha_",
  sub(".", "_", sub("-", "m", format(alphas, scientific = TRUE)), fixed = TRUE)
  )

# Define connectivity (exponential decay)
alpha <- 0.67 / 1e6
p_matrix <- exp(-dist_mat * alpha)

# Calculate equivalent connected area (ECA) and dECA.
ECA_full <- sqrt(sum(outer(areas, areas) * p_matrix))

get_deca_i <- function(i) {
  areas_sub <- areas[-i]
  p_sub <- p_matrix[-i, -i]
  ECA_sub <- sqrt(sum(outer(areas_sub, areas_sub) * p_sub))

  return(ECA_full - ECA_sub)
}

dECA <- sapply(seq_len(length(areas)), get_deca_i)

# Assign clusters based on a distance threshold
f <- 0.5
max_dist <- log(f) / (-alpha)
max_dist <- round(max_dist / 1e6, 0) * 1e6
adj <- dist_mat <= max_dist
diag(adj) <- FALSE

g <- igraph::graph_from_adjacency_matrix(adj, mode = "undirected")
clusters <- igraph::components(g)$membership

# Compute cluster-wise ECA
clECA <- numeric(length(clusters))
for (cl in unique(clusters)) {
  indices <- which(clusters == cl)
  areas_cl <- areas[indices]
  p_cl <- p_matrix[indices, indices]
  ECA_cl <- sqrt(sum(outer(areas_cl, areas_cl) * p_cl))
  clECA[indices] <- ECA_cl
}

dECA_df <- data.frame(
  ID = biomes_sub$ID,
  dECA = dECA,
  clusterECA = clECA,
  cluster = clusters
) %>%
  dplyr::bind_cols(
    as.data.frame(connectedness)
  )

write.csv(
  dECA_df,
  file = file.path(
    dir_imeb, "dECA", paste0("biome", biome_id, ".csv")
    ),
  row.names = FALSE
)