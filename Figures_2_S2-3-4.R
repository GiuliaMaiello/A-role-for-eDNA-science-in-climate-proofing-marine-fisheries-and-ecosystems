#### Load Libraries ####
library(dplyr)
library(ggplot2)
library(ggrepel)
library(leaflet)
library(reshape2)
library(tidyr)
library(tidytable)
library(tidyverse)
library(vegan)

#### Load data ####
Faf_data_long = readRDS("FaF_data_long.rData")
FishFeed <- dcast(data = Faf_data_long, Sample + Paper+ Lat + Lon+ Year + Month + Distance + ID + Depth + temp ~ species, fun.aggregate = sum, value.var = "value")

#### Boxplot Latitude/Year ####
Fishfeed_paper <- FishFeed %>% 
  select("Year", "ID") %>%
  unique() %>%
  mutate(n = 1) %>%
  group_by(Year) %>%
  summarise(ntot = sum(n))

BoxPlot_latYear <- ggplot(FishFeed, aes(x = factor(Year), y = Lat)) + 
  geom_boxplot(fill = "#BDAAD2", outlier.shape = NA) + 
  geom_jitter(width = 0.1, alpha = 0.6, size = 0.8, color = "black") +                        
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),               
        panel.background = element_blank(), axis.line = element_line(colour = "black"),             
        legend.position = "none") + 
  labs(title = "Latitude per Year", x = "Year", y = "Latitude")

#### PCA color-coded by paper ####
FishFeed_rda = FishFeed %>% 
  select(-c("Sample" , "Paper","Lat", "Lon", "Year", "Month", "Distance", "ID", "Depth", "temp")) 

FishFeed_env = FishFeed %>% select(c("Sample" , "Paper","Lat", "Lon", "Year", "Month", "Distance", "ID", "Depth", "temp")) %>% 
  mutate(
    Lat_range = case_when(
      Lat <= 43   ~ "Lat_35-43",
      Lat > 43 & Lat < 48   ~ "Lat_43-48",
      Lat >= 48 & Lat < 52 ~ "Lat_48-52",
      Lat >= 52 & Lat < 58 ~ "Lat_52-58",
      Lat >= 58  ~ "Lat_58-90"))  %>% 
  mutate(Depth = -1* Depth) %>% 
  mutate(
    Depth_range = case_when(
      Depth <= 5   ~ "1.Depth_0-5",
      Depth > 5 & Depth < 20   ~ "2.Depth_5-20",
      Depth >= 20 & Depth < 50 ~ "3.Depth_20-50",
      Depth >= 50 & Depth < 100 ~ "4.Depth_50-100",
      Depth >= 100 & Depth < 500 ~ "5.Depth_100-500",
      Depth >= 500  ~ "6.Depth_>500"))  %>% 
  mutate(Year = as.character(Year))

distinct_43_manual <- c("red", "blue", "green", "yellow", "purple",
                        "orange", "brown", "cyan", "magenta", "limegreen",
                        "maroon", "navy", "black", "gray", "violet",
                        "skyblue", "salmon", "tan", "turquoise", "wheat",
                        "steelblue", "springgreen", "sienna", "gold",
                        "rosybrown", "royalblue", "plum", "palevioletred",
                        "orchid", "mistyrose", "moccasin", "mediumvioletred",
                        "mediumturquoise", "mediumspringgreen", "mediumseagreen",
                        "mediumpurple", "mediumorchid", "mediumblue",
                        "lightsalmon", "lightseagreen", "lightskyblue",
                        "lightcoral", "darkgreen")


palette <- colorFactor(palette = distinct_43_manual, domain = FishFeed_env$ID)

## PCA caluculation ##
pca_result <- rda(FishFeed_rda)
summary(pca_result)
perc <- round(100*(summary(pca_result)$cont$importance[2, 1:4]), 2)

## Extract scores ##
smry <- summary(pca_result)

pca_scores <- scores(pca_result, display = "sites")
pca_scores <- as.data.frame(pca_scores)
pca_arrows <- scores(pca_result, display = "species")
pca_arrows <- data.frame(pca_arrows[,1:2])
pca_arrows$Func = row.names(pca_arrows)

rownames(pca_arrows) <- NULL
pca_arrows = pca_arrows %>% 
  filter(PC1 < -0.25 | PC1 > 0.25 |
           PC2 < -0.25 | PC1 > 0.25 )

pca_scores$Paper = FishFeed_env$Paper


pca.plot = ggplot(pca_scores, aes(x=PC1, y=PC2)) +
  geom_point(aes(x = PC1, y = PC2, fill = Paper), size = 3, shape = 21, alpha = 0.5) +
  scale_fill_manual(values = distinct_43_manual) +
  geom_hline(yintercept=0, linetype="dotted") +
  geom_vline(xintercept=0, linetype="dotted") +
  geom_segment(data=pca_arrows, aes(x=0, xend=PC1, y=0, yend=PC2),
               color="black", arrow=arrow(length=unit(0.01,"npc"))) +
  geom_label_repel(data=pca_arrows,
                   aes(x=PC1,y=PC2,label=Func,
                       hjust=0.5*(1-sign(PC1)),vjust=0.5*(1-sign(PC2))),
                   color="black", size=3, fontface  = "italic")+
  xlab(paste0("PC1 (", perc[1],"%)"))+
  ylab(paste0("PC2 (", perc[2],"%)"))+
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.line = element_line(colour = "black"),
        legend.position = "right")+
  ggtitle("PCA")

pca.plot

#### Remove samples in Liu et al. and all the samples from 2011 ####
FishFeed_clean = FishFeed %>% filter(Paper != "04") %>% filter(Year != "2011")

FishFeed_clean <- FishFeed_clean %>%
  select(1:10, which(colSums(select(., -(1:10)) != 0) > 0) + 10)

FishFeed_env_clean <- FishFeed_env %>%
  filter(Year != 2011, Paper != 4)

#### Barplot rank species and Scatter plot ####
FishFeed_bar = FishFeed_clean %>% select(-c("Sample" , "Paper","Lat", "Lon", "Year", "Month", "Distance", "Depth", "temp"))

FishFeed_long <- FishFeed_bar %>% pivot_longer(cols = -ID,
                                               names_to = "species",
                                               values_to = "value")

FishFeed_long$species <- gsub("\\.", " ", FishFeed_long$species)
FishFeed_long <- FishFeed_long %>%
  filter(!species %in% c("Onchorynchus mykiss", "Oncorhynchus mykiss", "Alopias vulpinus", "Centroscymnus crepidater", "Cetorhinus maximus",
                         "Etmopterus sp.", "Galeus melastomus", "Lamna nasus", "Mustelus asterias",
                         "Prionace glauca", "Scyliorhinus stellaris", "Somniosus sp.", "Scyliorhinus canicula",
                         "Squalus acanthias", "Amblyraja radiata", "Dasyatis pastinaca", "Dasyatis tortonesei",
                         "Dipturus sp.", "Leucoraja circularis", "Leucoraja fullonica", "Leucoraja naevus",
                         "Myliobatis aquila", "Raja brachyura", "Raja clavata", "Raja microocellata", 
                         "Raja montagui", "Raja undulata", "Torpedo marmorata" , "Chimaera monstrosa", "Hydrolagus affinis", "Hydrolagus mirabilis"))
top_species <- FishFeed_long %>% filter(!is.na(value) & value != 0) %>%
  group_by(species) %>%
  summarise(frequency = n_distinct(ID),
            total_abund = sum(value)) %>% 
  arrange(desc(frequency)) %>% slice_head(n = 50)

top_species$frequency <- top_species$frequency/1657 
top_species$species <- fct_rev(factor(top_species$species, levels = top_species$species))

BarPlot <- ggplot(top_species, aes(x = species, y = frequency, fill = species)) +                      
  geom_bar(stat = "identity", fill = "steelblue") + 
  labs(x = "Species", y = "Frequency of occurrence") + 
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),               
        panel.background = element_blank(), axis.line = element_line(colour = "black"),             
        legend.position = "none", axis.text.x = element_text(angle = 0, hjust = 1),
        axis.text.y = element_text(face = "italic")) + 
  coord_flip()

BarPlot

cor_test <- cor.test(top_species$total_abund, top_species$frequency, method = "spearman")
rho <- cor_test$estimate
r2 <- rho^2

Scatter_plot <- ggplot(top_species, aes(x = total_abund, y = frequency)) +
  geom_point(color = "steelblue", size = 7) +
  labs(x = "Hellinger-transformed read averages",y = "Frequency of occurrence") +
  annotate("text",x = Inf, y = Inf,
    label = paste0("Spearman R² = ", round(r2, 2)),
    hjust = 1.1, vjust = 1.5, size = 8) +
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),               
        panel.background = element_blank(), axis.line = element_line(colour = "black"),             
        legend.position = "none", axis.text.x = element_blank(),
        axis.text.y = element_blank(),
        axis.title.x = element_text(size = 18),
        axis.title.y = element_text(size = 18))

#### Boxplots Alpha diversity ####
species_data_all <- FishFeed_clean %>% select(-c("Sample" , "Paper","Lat", "Lon", "Year", "Month", "Distance", "ID", "Depth", "temp"))
shannon_all <- diversity(species_data_all, index = "shannon")
richness_all <- specnumber(species_data_all)
diversity_df_all <- data.frame( Year = FishFeed_clean$Year, Shannon = shannon_all, Richness = richness_all)

Richness_all <- ggplot(diversity_df_all, aes(x = factor(Year), y = Richness)) + 
  geom_boxplot(fill = "#64C08D", outlier.shape = NA) + 
  geom_jitter(width = 0.1, alpha = 0.6, size = 0.8, color = "black") +                        
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),               
        panel.background = element_blank(), axis.line = element_line(colour = "black"),             
        legend.position = "none") + 
  labs(title = "Species Richness per Year all latitude", x = "Year", y = "Number of Species")

BoxPlot_latYear_clean <- ggplot(FishFeed_env_clean, aes(x = factor(Year), y = Lat)) + 
  geom_boxplot(fill = "#BDAAD2", outlier.shape = NA) + 
  geom_jitter(width = 0.1, alpha = 0.6, size = 0.8, color = "black") +                        
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),               
        panel.background = element_blank(), axis.line = element_line(colour = "black"),             
        legend.position = "none") + 
  labs(title = "Latitude per Year", x = "Year", y = "Latitude")
