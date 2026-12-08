#### Libraries ####
library("dplyr")
library("geosphere")
library("ggplot2")
library("ggrepel")
library("Hmisc")
library("openxlsx")
library("purrr")
library("reshape2")
library("rgbif")
library("stringr")
library("tibble")
library("tidyverse")
library("vegan")

#### Load and manipulate data ####
Faf_data_long = readRDS("FaF_data_long.rData")
Faf_data_long <- Faf_data_long %>%
  group_by(Year, Month) %>%
  mutate(
    temp = {
      temp <- temp
      lon <- Lon
      lat <- Lat
      
      na_idx <- which(is.na(temp) & !is.na(lon) & !is.na(lat))
      ok_idx <- which(!is.na(temp) & !is.na(lon) & !is.na(lat))
      
      if (length(ok_idx) > 0 && length(na_idx) > 0) {
        for (i in na_idx) {
          d <- distHaversine(
            c(lon[i], lat[i]),
            cbind(lon[ok_idx], lat[ok_idx])
          )
          if (all(is.na(d))) next
          temp[i] <- temp[ok_idx[which.min(d)]]
        }
      }
      temp
    }
  ) %>%
  ungroup()
Faf_data_long$species <- gsub("\\.", " ", Faf_data_long$species)
Faf_data_long <- Faf_data_long %>%
  filter(!species %in% c("Kareius bicoloratus", "Onchorynchus mykiss", "Oncorhynchus mykiss", "Sander lucioperca", "Gymnocephalus cernua", "Alopias vulpinus", "Centroscymnus crepidater", "Cetorhinus maximus",
                         "Etmopterus sp", "Galeus melastomus", "Lamna nasus", "Mustelus asterias", "Dipturus sp", "Somniosus sp",
                         "Prionace glauca", "Scyliorhinus stellaris", "Somniosus sp.", "Scyliorhinus canicula",
                         "Squalus acanthias", "Amblyraja radiata", "Dasyatis pastinaca", "Dasyatis tortonesei",
                         "Dipturus sp.", "Leucoraja circularis", "Leucoraja fullonica", "Leucoraja naevus",
                         "Myliobatis aquila", "Raja brachyura", "Raja clavata", "Raja microocellata", 
                         "Raja montagui", "Raja undulata", "Torpedo marmorata" , "Chimaera monstrosa", "Hydrolagus affinis", "Hydrolagus mirabilis"))
Faf_data <- dcast(data = Faf_data_long, Sample + Paper+ Lat + Lon+ Year + Month + Distance + ID + Depth + temp ~ species, fun.aggregate = sum, value.var = "value")

Faf_data_clean = Faf_data %>% filter(Paper != "04") %>% filter(Year != "2011")
Faf_data_clean <- Faf_data_clean %>%
  select(1:10, which(colSums(select(., -(1:10)) != 0) > 0) + 10)
write.xlsx(Faf_data_clean, file = "Species_ordination.xlsx")
FaF_pcoa = Faf_data_clean %>% 
  select(-c("Sample", "Paper","Lat", "Lon", "Year", "Depth", "Distance", "Month", "temp")) %>% 
  column_to_rownames(var = "ID")

FaF_env = Faf_data_clean %>% select(c("Sample", "Lat", "Lon", "Year", "ID", "Paper", "Depth", "Distance", "temp")) %>% 
  mutate(
    Lat_range = case_when(
      Lat <= 42   ~ "Lat_35-43",
      Lat > 42 & Lat < 48.2   ~ "Lat_43-48",
      Lat >= 48.2 & Lat < 52 ~ "Lat_48-52",
      Lat >= 52 & Lat < 62 ~ "Lat_52-62",
      Lat >= 62  ~ "Lat_62-90"))  %>% 
  mutate(Depth = -1* Depth) %>% 
  mutate(
    Depth_range = case_when(
      Depth <= 5   ~ "1.Depth_0-5",
      Depth > 5 & Depth < 20   ~ "2.Depth_5-20",
      Depth >= 20 & Depth < 50 ~ "3.Depth_20-50",
      Depth >= 50 & Depth < 100 ~ "4.Depth_50-100",
      Depth >= 100 & Depth < 500 ~ "5.Depth_100-500",
      Depth >= 500  ~ "6.Depth_>500"))  %>% 
  mutate(
    Temp_range = case_when(
      temp <= 5   ~ "5.Temp_<5",
      temp > 5 & temp < 11   ~ "4.Temp_5-11",
      temp >= 11 & temp < 13 ~ "3.Temp_11-13",
      temp >= 13 & temp < 16 ~ "2.Temp_13-16",
      temp >= 16  ~ "1.Temp_>18")) 
FaF_env$Year <- as.factor(FaF_env$Year)
FaF_env$value <- 1

#### Calculate and plot PCoA ####
## Robust Aitchison distance and PCoA ##
aitchison_dist_FaF <- vegdist(FaF_pcoa, method = "robust.aitchison")
pcoa_result_FaF <- cmdscale(aitchison_dist_FaF, eig = TRUE, k = 4)
perc_FaF <- round(100 * pcoa_result_FaF$eig / sum(pcoa_result_FaF$eig[pcoa_result_FaF$eig > 0]), 2)

## Extract PCoA scores ##
pcoa_scores_FaF <- as.data.frame(pcoa_result_FaF$points[, 1:2])
colnames(pcoa_scores_FaF) <- c("PCoA1", "PCoA2")
pcoa_scores_FaF$ID <- rownames(pcoa_scores_FaF)
rownames(pcoa_scores_FaF) <- NULL
pcoa_scores_FaF <- left_join(pcoa_scores_FaF, FaF_env)

## Pearson correlations between each species (Hellinger data) and the first two axes ##
species_corrs  <- apply(FaF_pcoa, 2, function(x) cor(x, pcoa_scores_FaF$PCoA1, method = "pearson"))
species_corrs2 <- apply(FaF_pcoa, 2, function(x) cor(x, pcoa_scores_FaF$PCoA2, method = "pearson"))
pcoa_species_FaF <- data.frame(
  species = names(species_corrs),
  PCoA1 = species_corrs,
  PCoA2 = species_corrs2
)
pcoa_species_FaF <- pcoa_species_FaF %>%
  filter(abs(PCoA1) >= 0.1 | abs(PCoA2) >= 0.1)

## Fit environmental variables ##
stopifnot(identical(FaF_env$ID, rownames(FaF_pcoa)))   # env rows must be in the same order as the samples
set.seed(123)
en = envfit(pcoa_result_FaF, FaF_env[, c("Lat", "Year", "Distance", "temp")],
            permutations = 9999, na.rm = TRUE)
en_coord_cont = as.data.frame(scores(en, "vectors"))
en_coord_cont$type <- c("Latitude", "Distance", "Temperature")

en_coord_cat = as.data.frame(scores(en, "factors"))
en_coord_cat$type = rownames(en_coord_cat)

envfit_results <- data.frame(
  variable = rownames(en$vectors$arrows),
  r2 = en$vectors$r,
  pval = en$vectors$pvals)

## Rescale species and environmental vectors to the range of the sample scores ##
max1 <- max(abs(pcoa_scores_FaF$PCoA1))
max2 <- max(abs(pcoa_scores_FaF$PCoA2))

sp_mult <- 0.8 * min(max1 / max(abs(pcoa_species_FaF$PCoA1)),
                     max2 / max(abs(pcoa_species_FaF$PCoA2)))
pcoa_species_FaF$PCoA1 <- pcoa_species_FaF$PCoA1 * sp_mult
pcoa_species_FaF$PCoA2 <- pcoa_species_FaF$PCoA2 * sp_mult

ar_mult <- 0.8 * min(max1 / max(abs(en_coord_cont$Dim1)),
                     max2 / max(abs(en_coord_cont$Dim2)))
en_coord_cont$Dim1_s <- en_coord_cont$Dim1 * ar_mult
en_coord_cont$Dim2_s <- en_coord_cont$Dim2 * ar_mult

## Plot ##
PCoAplot_FaFall_temp <- ggplot(pcoa_scores_FaF, aes(x = PCoA1, y = PCoA2)) +
  geom_point(aes(fill = temp), colour = "gray", size = 3, shape = 21) +
  scale_fill_gradient2(
    low = "blue", mid = "white", high = "red",
    midpoint = median(pcoa_scores_FaF$temp, na.rm = TRUE) - 1,
    name = "Temperature") +
  geom_hline(yintercept = 0, linetype = "dotted") +
  geom_vline(xintercept = 0, linetype = "dotted") +
  geom_point(data = pcoa_species_FaF,
             aes(x = PCoA1, y = PCoA2), shape = 21, fill = "black", color = "black", size = 2) +
  geom_text_repel(data = pcoa_species_FaF,
                  aes(x = PCoA1, y = PCoA2, label = species), color = "black", size = 3.5,
                  fontface = "italic", max.overlaps = 40) +
  geom_segment(data = en_coord_cont, aes(x = 0, y = 0, xend = Dim1_s, yend = Dim2_s),
               linewidth = 1.5, arrow = arrow(length = unit(0.3, "cm")), alpha = 0.8,
               colour = c("blue3", "darkgreen", "firebrick4")) +
  geom_text(data = en_coord_cont, aes(x = Dim1_s * 1.05, y = Dim2_s * 1.05),
            colour = c("blue3", "darkgreen", "firebrick4"),
            fontface = "bold", label = en_coord_cont$type, size = 5) +
  geom_point(data = en_coord_cat, aes(x = Dim1, y = Dim2),
             shape = "diamond", size = 3, alpha = 0.8, colour = "black") +
  geom_text(data = en_coord_cat, aes(x = Dim1, y = Dim2), colour = "black",
            fontface = "bold", label = row.names(en_coord_cat), size = 4) +
  xlab(paste0("PCO1 (", round(perc_FaF[1], 2), "%)")) +
  ylab(paste0("PCO2 (", round(perc_FaF[2], 2), "%)")) +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.line = element_line(colour = "black"),
        legend.position = "right")
PCoAplot_FaFall_temp

#### GBIF analyses ####
Env_species <- read.xlsx("Eco_Info.xlsx")
Env_species <- Env_species %>%
  filter(Climate %in% c("ColdT", "Deep", "WarmT", "Boreal", "Tropical"))
Env_species <- Env_species %>%
  select(Species, Climate)
All_species <- Env_species$Species

## Dowload GBIF occurrences and calculate centroid ##
Sys.setenv(GBIF_USER  = "your_username",
           GBIF_PWD   = "your_password",
           GBIF_EMAIL = "your_email")

nz <- function(x) if (is.null(x) || length(x) == 0) NA else x

audit <- map_dfr(All_species, function(sp) {
  b <- name_backbone(name = sp)
  tibble(query_species = sp,
         matchType     = as.character(nz(b[["matchType"]])),
         status        = as.character(nz(b[["status"]])),
         matched_as    = as.character(nz(b[["scientificName"]])),
         usageKey      = as.character(nz(b[["usageKey"]])))
})

audit %>%
  filter(is.na(status) | status != "ACCEPTED" | matchType != "EXACT") %>%
  print(n = Inf)

table(is.na(audit$usageKey))     # should be almost all FALSE

# Box for the centroid
cen_lat <- "36,90";  cen_lon <- "-28,30"
# Box for the maximum coordinates
max_lat <- "36,90";  max_lon <- "-28,30"

Gbif_distr <- data.frame()
for (i in 1:nrow(audit)) {
  
  sp <- audit$query_species[i]
  k  <- audit$usageKey[i]
  
  if (is.na(k)) {
    tmp <- data.frame(species = sp, n_records = 0, centroid_lon = NA, centroid_lat = NA,
                      max_lon = NA, max_lat = NA, truncated = NA)
    Gbif_distr <- rbind(Gbif_distr, tmp)
    next
  }
  
  c_lat <- tryCatch(
    occ_search(taxonKey = k, hasCoordinate = TRUE, occurrenceStatus = "PRESENT",
               decimalLatitude = cen_lat, decimalLongitude = cen_lon,
               facet = "decimalLatitude", facetLimit = 100000, limit = 0)$facets$decimalLatitude,
    error = function(e) NULL)
  c_lon <- tryCatch(
    occ_search(taxonKey = k, hasCoordinate = TRUE, occurrenceStatus = "PRESENT",
               decimalLatitude = cen_lat, decimalLongitude = cen_lon,
               facet = "decimalLongitude", facetLimit = 100000, limit = 0)$facets$decimalLongitude,
    error = function(e) NULL)
  
  m_lat <- tryCatch(
    occ_search(taxonKey = k, hasCoordinate = TRUE, occurrenceStatus = "PRESENT",
               decimalLatitude = max_lat, decimalLongitude = max_lon,
               facet = "decimalLatitude", facetLimit = 100000, limit = 0)$facets$decimalLatitude,
    error = function(e) NULL)
  m_lon <- tryCatch(
    occ_search(taxonKey = k, hasCoordinate = TRUE, occurrenceStatus = "PRESENT",
               decimalLatitude = max_lat, decimalLongitude = max_lon,
               facet = "decimalLongitude", facetLimit = 100000, limit = 0)$facets$decimalLongitude,
    error = function(e) NULL)
  
  # Centroid (weighted mean of the values by their counts)
  if (is.null(c_lat) || is.null(c_lon) || nrow(c_lat) == 0) {
    centroid_lat <- NA; centroid_lon <- NA; n_rec <- 0
  } else {
    centroid_lat <- sum(as.numeric(c_lat$name) * as.numeric(c_lat$count)) / sum(as.numeric(c_lat$count))
    centroid_lon <- sum(as.numeric(c_lon$name) * as.numeric(c_lon$count)) / sum(as.numeric(c_lon$count))
    n_rec <- sum(as.numeric(c_lat$count))
  }
  
  # Maximum coordinates
  if (is.null(m_lat) || is.null(m_lon) || nrow(m_lat) == 0) {
    max_lat_v <- NA; max_lon_v <- NA
  } else {
    max_lat_v <- max(as.numeric(m_lat$name))
    max_lon_v <- max(as.numeric(m_lon$name))
  }
  
  # Flag if any facet hit the limit (results would be incomplete)
  trunc <- any(c(nrow(c_lat), nrow(c_lon), nrow(m_lat), nrow(m_lon)) >= 100000, na.rm = TRUE)
  
  tmp <- data.frame(species = sp, n_records = n_rec,
                    centroid_lon = centroid_lon, centroid_lat = centroid_lat,
                    max_lon = max_lon_v, max_lat = max_lat_v, truncated = trunc)
  Gbif_distr <- rbind(Gbif_distr, tmp)
  
  Sys.sleep(0.2)
}

Gbif_distr
table(Gbif_distr$truncated, useNA = "ifany")    # should be all FALSE
sum(is.na(Gbif_distr$centroid_lat))             # species with no records

InData <- Faf_data_clean %>%
  select(-c(Paper, Month, Depth, ID, Distance, temp))

All_species_distr <-  melt(InData, id.vars = c("Sample", "Lat", "Lon", "Year"))
All_species_distr$variable <- gsub("\\.", " ", All_species_distr$variable)

colnames(All_species_distr) <- c("Sample", "Lat", "Long", "Year", "Species", "value")
Env_species <- Env_species %>% distinct(Species, .keep_all = TRUE)

All_sp_ecology <- list(All_species_distr, Env_species) %>%
  reduce(left_join, by = "Species")

All_sp_ecology$Lat <- as.numeric(All_sp_ecology$Lat)
All_sp_ecology$Long <- as.numeric(All_sp_ecology$Long)
All_sp_ecology$value <- as.numeric(All_sp_ecology$value)

centroids_Species <- All_sp_ecology %>%
  group_by(Species, Year) %>%
  dplyr::summarise(
    total_abundance = sum(value, na.rm = TRUE),
    sum_long        = sum(Long * value, na.rm = TRUE),
    sum_lat         = sum(Lat  * value, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    centroid_long_sp = sum_long / total_abundance,
    centroid_lat_sp  = sum_lat  / total_abundance
  ) %>%
  select(-sum_long, -sum_lat) %>%
  rename(species = Species) %>%
  filter(species %in% Env_species$Species) %>%
  filter(!is.na(centroid_lat_sp))

delta_Lat <- centroids_Species %>%
  left_join(Gbif_distr, by = "species") %>%
  mutate(delta_lat = centroid_lat_sp - centroid_lat)

delta_Lat <- delta_Lat %>%
  mutate(Direction = ifelse(delta_lat > 0, "Positive", "Negative")) %>%
  filter(!is.na(delta_lat))
colnames(Env_species) <- c("species", "EnvTemp")
delta_Lat <- left_join(delta_Lat, Env_species)

delta_Lat$species <- as.character(delta_Lat$species)
delta_Lat$species <- factor(
  delta_Lat$species,
  levels = rev(sort(unique(delta_Lat$species)))
)

order_levels <- c(  "Tropical", "WarmT", "ColdT", "Boreal", "Deep" )
delta_Lat$EnvTemp <- factor(delta_Lat$EnvTemp, levels = order_levels)
delta_Lat$delta_lat <- unlist(delta_Lat$delta_lat)
color_lat = c("darkred", "tomato", "steelblue", "purple2", "darkblue")

Boxplot_Gbif <- ggplot(delta_Lat, aes(x = EnvTemp, y = delta_lat, fill = EnvTemp)) +
  geom_boxplot(alpha = 0.5) +
  scale_fill_manual(values = color_lat) +
  geom_jitter(width = 0.2, alpha = 0.5, size = 6) +
  scale_y_continuous(limits = c(-40, 40)) +
  theme(legend.key = element_blank(), 
        axis.text.x = element_text(colour = "black", size = 20,  vjust = 0.3, hjust = 1), 
        axis.text.y = element_text(colour = "black", size = 18),
        axis.ticks.y = element_blank(),
        axis.title.y = element_blank(),
        panel.background = element_blank(), 
        panel.border = element_rect(colour = "black", fill = NA, size = 1.2), 
        legend.position = "none") +
  coord_flip() +
  labs(y = "Delta Latitude")

#### Heat Map ####
All_species_distr <- All_species_distr %>%
  select(-c("Lat", "Long", "Year"))
All_species_distr$value <- as.numeric(All_species_distr$value)
All_species_distr <- All_species_distr %>%
  filter(Species %in% pcoa_species_FaF$species)

All_species_data <- dcast(data = All_species_distr, Species ~ Sample, value.var = "value", fun.aggregate = sum)
All_species_data$occurece <- specnumber(All_species_data)

All_species_data <- All_species_data %>%
  select(-occurece)
All_species_data <- as.data.frame(All_species_data)
rownames(All_species_data) <- All_species_data[,1]

All_species_data <- All_species_data[, -1]
species_heat <- data.frame(species = row.names(All_species_data))
ord <- name_backbone_checklist(species_heat$species)
species_heat$order <- ord$order
species_heat$order[species_heat$species %in% c("Ammodytes sp", "Ctenolabrus rupestris", "Symphodus melops")] <- "Labriformes"
anyNA(species_heat$order)                    # should be FALSE

species_order <- species_heat %>%
  dplyr::arrange(order, species) %>%
  dplyr::pull(species)
n_sp <- length(species_order)

## Spearman correlation ##
df_t <- t(All_species_data)             
res  <- rcorr(as.matrix(df_t), type = "spearman")
corr_matrix <- res$r
p_matrix    <- res$P
sig_matrix  <- corr_matrix
sig_matrix[p_matrix > 0.05] <- NA   

## Long format, ordered, upper triangle ##
assoc_df <- melt(corr_matrix)
colnames(assoc_df) <- c("Species1", "Species2", "Association")
max_val <- max(abs(assoc_df$Association), na.rm = TRUE)

assoc_df <- assoc_df %>%
  dplyr::mutate(Species1 = factor(Species1, levels = species_order),
                Species2 = factor(Species2, levels = species_order),
                i = as.numeric(Species1),
                j = as.numeric(Species2)) %>%
  dplyr::filter(i <= j)
sum(is.na(assoc_df$Species1))         

diag_labels <- assoc_df %>% dplyr::filter(i == j)

## Position of the order labels ##
order_pos <- species_heat %>%
  dplyr::arrange(order, species) %>%
  dplyr::mutate(pos = seq_along(species)) %>%
  dplyr::group_by(order) %>%
  dplyr::summarise(mid = mean(pos), .groups = "drop")

label_offset <- 16

## Heat Map ##
heatmap <- ggplot(assoc_df, aes(Species1, Species2, fill = Association)) +
  geom_tile(color = "grey90") +
  geom_text(data = diag_labels,                       # species names on the diagonal
            aes(label = Species1),
            angle = 270, hjust = 0, vjust = 0,
            size = 3, fontface = "italic") +
  geom_text(data = order_pos,                         # order names on the left
            aes(x = 0.5 - label_offset, y = mid, label = order),
            inherit.aes = FALSE, hjust = 1, size = 4.5, fontface = "bold") +
  scale_fill_gradient2(
    low = "darkgreen", mid = "white", high = "darkorange",
    midpoint = 0, limits = c(-max_val, max_val)
  ) +
  coord_fixed(xlim = c(0.5, n_sp + 0.5), ylim = c(0.5, n_sp + 0.5),
              expand = FALSE, clip = "off") +
  theme_minimal() +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.text.y = element_text(size = 12, face = "italic"),
    axis.title = element_blank(),
    plot.margin = margin(5, 5, 5, 140)
  )

heatmap
