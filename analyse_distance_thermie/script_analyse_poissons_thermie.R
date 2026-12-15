#### Script de vérification de la distance entre points de mesure thermie et points de prélèvement poissons ####

# Libraries ----
library(openxlsx)
library(readxl)
library(tidyverse)
library(tidygraph)
library(sf)
library(sfnetworks)
library(igraph)
library(stppSim)

# Données d'entrée ----
setwd("R:/DGD-PCE/DSUED/EMA/Louise_LITRICO_2026/Points poissons-thermie") # mofifier si besoin

carthage_TH <- st_read("BD Carthage/TronconHydrograElt_FXX-shp/TronconHydrograElt_FXX.shp")

data_aspe <- read.csv2("Aspe_station_point_nb_operation_14202609161416.csv",
                       header = TRUE) |>
  select(station_code_sandre,
         point_code_wama,
         point_x_l93,
         point_y_l93) |>
  mutate(X_poisson = as.numeric(point_x_l93), Y_poisson = as.numeric(point_y_l93)) |>
  st_as_sf(coords = c("X_poisson", "Y_poisson"), 
           crs = 2154,
           remove = FALSE) |>
  mutate(code_station = as.numeric(station_code_sandre)) # attention, plusieurs points par code station !!

data_thermie <- read.csv2("20260112_liste_PDM_RNT_définitive.csv") |>
  rename(
    "Station.SQT.sandre.la.plus.proche" = "Station.STQ.sandre.la.plus.proche.du.pdm..en.rouge.si.la.station.la.plus.proche.n.est.pas.la.station.renseignee..dans.RNT.",
    "Station_a_rattacher" = "Rattachement.a.la.station.prevue.est.il.a.etudier.",
    "code_station_thermie" = "code.station.code.pdm") |>
  st_as_sf(
    coords = c("Xpdm.en.Lambert.93", "Ypdm.en.Lambert.93"),
    crs = 2154,
    remove = FALSE) |>
  mutate(code_station = as.factor(str_split_i(code_station_thermie, "-", 1))) |>
  select(code_station,
         code_station_thermie,
         Xpdm.en.Lambert.93,
         Ypdm.en.Lambert.93) |>
  distinct(Xpdm.en.Lambert.93, Ypdm.en.Lambert.93, .keep_all = TRUE) # retire les doublons

# Résultat jointure QGIS ----
# la jointure a permis récupérer le plus proche voisin à vol d'oiseau
groupe1_thermie <- st_read("verification_thermie.gpkg", layer = "Point_thermie_proche_station_poisson") |> 
  rename(code_poissons = station_code_sandre,
         X = Xpdm.en.Lambert.93,
         Y = Ypdm.en.Lambert.93,
         code_sandre = code_station,
         code_station = code_station_thermie) |> 
  mutate(code_poissons = as.numeric(code_poissons),
         code_sandre = as.numeric(code_sandre)) |> 
  mutate(same_code = ifelse(code_sandre == code_poissons, "TRUE", "FALSE")) |> 
  mutate(code_analyse = paste0(code_sandre,"/", code_station, "/", point_code_wama)) |> 
  filter(same_code == "TRUE"& n == 1) |> 
  select(code_sandre,
         code_analyse,
         X, 
         Y) |> 
  mutate(type = "thermie") |> 
  st_drop_geometry() |> 
  st_as_sf(coords = c("X", "Y"), crs = 2154, remove = FALSE)

groupe1_poissons <- st_read("verification_thermie.gpkg", layer = "Point_thermie_proche_station_poisson") |> 
  rename(code_thermie = code_station,
         X = X_poisson,
         Y = Y_poisson,
         code_sandre = station_code_sandre,
         code_station = point_code_wama) |> 
  mutate(code_sandre = as.numeric(code_sandre),
         code_thermie = as.numeric(code_thermie)) |> 
  mutate(same_code = ifelse(code_sandre == code_thermie, "TRUE", "FALSE")) |> 
  mutate(code_analyse = paste0(code_sandre,"/", code_station_thermie, "/", code_station)) |> 
  filter(same_code == "TRUE"& n == 1) |> 
  select(code_sandre,
         code_analyse,
         X, 
         Y) |> 
  mutate(type = "poisson") |> 
  st_drop_geometry() |> 
  st_as_sf(coords = c("X", "Y"), crs = 2154, remove = FALSE)

# Création graphe ----
groupe1 <- bind_rows(groupe1_thermie, groupe1_poissons)

network <- carthage_TH |> 
  select(geometry) |> 
  st_zm(drop = TRUE, what = "ZM") |>  # retirer la coordonnée Z qui est inutile et bloque la suite
  as_sfnetwork(directed = TRUE) |>  # dans le sens du cours d'eau donnée par Carthage
  st_network_blend(groupe1) |> # rajouter les points poissons/thermie en tant que sommet du graphe
  activate("edges") %>% mutate(weight = as.numeric(st_length(geometry))) # récupérer la longueur en mètres

degre <- igraph::degree(network) # récupérer la connectivité de chaque noeud
confluence_noeuds <- which(degre >= 3)

# Boucle for pour chaque couple de points poissons-thermie ----
resultat <- lapply(unique(groupe1$code_analyse), function(i){ # pour chaque couple de points poisson-thermie
  
  message("Processing station ", i)
  
  station_thermie <- groupe1_thermie %>%
    filter(code_analyse == i)
  
  station_poissons <- groupe1_poissons %>%
    filter(code_analyse == i)

  results_list <- vector("list", length = nrow(station_thermie)) 
  
  # Pour chaque point, vérifier la distance à chaque station et le chemin emprunté 
  for (j in seq_len(nrow(station_thermie))) {
    
    # Récupérer le chemin vers chaque station
    shortest_paths <- st_network_paths(
      network,
      from = station_thermie[j, ],
      to = station_poissons,
      mode = "all")
    
    # Récupérer la distance vers chaque station
    shortest_distance <- st_network_cost(
      network,
      from = station_thermie[j, ],
      to = station_poissons,
      direction = "all")
    
    # Transformer sortie en dataframe 
    df_paths <- tibble::tibble(
      from_point_id = as.character(station_thermie$code_analyse[j]),
      to_station = as.character(station_poissons$code_analyse),
      distance = as.vector(shortest_distance),
      node_path = shortest_paths$node_paths)
    
    # Vérifier si une confluence est présente sur le chemin emprunté
    df_paths$confluence_crossed <- as.character(map_lgl(df_paths$node_path, ~ any(.x %in% confluence_noeuds)))
    df_paths$confluence_count <- map_int(df_paths$node_path, ~ sum(.x %in% confluence_noeuds))
    
    # Récupérer le résultat
    results_list[[j]] <- df_paths
    
  }
  
  dplyr::bind_rows(results_list)
  
}) 

# Mise en forme du tableau final ----
resultat_brut <- dplyr::bind_rows(resultat)

resultat_final <- resultat_brut |> 
  rename(code_analyse = from_point_id,
         confluence_franchie = confluence_crossed,
         confluences_total = confluence_count) |> 
  select(code_analyse, distance, confluence_franchie, confluences_total) |> 
  mutate(code_station = str_split_i(code_analyse, "/", 1),
         code_point_thermie = str_split_i(code_analyse, "/", 2),
         code_point_wama = str_split_i(code_analyse, "/", 3))

write.csv2(resultat_final, "Resultat_80%_points_thermie-poissons.csv")


# Analyse points restants ----
groupe2_thermie <- st_read("verification_thermie.gpkg", layer = "Point_thermie_proche_station_poisson") |> 
  rename(code_poissons = station_code_sandre,
         X = Xpdm.en.Lambert.93,
         Y = Ypdm.en.Lambert.93,
         code_sandre = code_station,
         code_station = code_station_thermie) |> 
  mutate(code_analyse = code_station) |> 
  select(code_sandre,
         code_analyse,
         X, 
         Y) |> 
  mutate(type = "thermie") |> 
  st_drop_geometry() |> 
  st_as_sf(coords = c("X", "Y"), crs = 2154, remove = FALSE) |> 
  distinct(.keep_all = TRUE)

stations_thermie <- as.vector(groupe2_thermie$code_sandre)

# sélection des points poissons proches mais avec un code sandre différent
groupe2_poissons_proche <- st_read("verification_thermie.gpkg", layer = "Point_thermie_proche_station_poisson") |> 
  rename(code_thermie = code_station,
         X = X_poisson,
         Y = Y_poisson,
         code_sandre = station_code_sandre,
         code_station = point_code_wama) |> 
  mutate(code_analyse = code_station_thermie) |> 
  select(code_sandre,
         code_station,
         code_analyse,
         X, 
         Y) |> 
  mutate(type = "poisson") |> 
  st_drop_geometry() |> 
  st_as_sf(coords = c("X", "Y"), crs = 2154, remove = FALSE) |> 
  distinct(.keep_all = TRUE)

# sélection des points poissons avec le même code sandre mais pas les plus proche
groupe2_poissons_code <- data_aspe |> 
  st_drop_geometry() |> 
  filter(station_code_sandre %in% stations_thermie) |> 
  left_join(groupe2_thermie |>   
              st_drop_geometry(), 
            by = c("station_code_sandre" = "code_sandre")) |> 
  select(-X, -Y) |> 
  rename(code_thermie = code_station,
         X = X_poisson,
         Y = Y_poisson,
         code_sandre = station_code_sandre,
         code_station = point_code_wama) |> 
  select(code_sandre,
         code_station,
         code_analyse,
         X, 
         Y) |> 
  mutate(type = "poisson") |> 
  st_drop_geometry() |> 
  st_as_sf(coords = c("X", "Y"), crs = 2154, remove = FALSE)
  distinct(.keep_all = TRUE)

groupe2_poissons <- bind_rows(groupe2_poissons_proche, groupe2_poissons_code)

groupe2 <- bind_rows(groupe2_thermie, groupe2_poissons)

# relance de l'analyse
network2 <- carthage_TH |> 
  select(geometry) |> 
  st_zm(drop = TRUE, what = "ZM") |>  # retirer la coordonnée Z qui est inutile et bloque la suite
  as_sfnetwork(directed = TRUE) |>  
  st_network_blend(groupe2) |> 
  activate("edges") |> 
  mutate(weight = as.numeric(st_length(geometry)))

degre <- igraph::degree(network2) # récupérer la connectivité de chaque noeud
confluence_noeuds <- which(degre >= 3)

resultat <- lapply(unique(groupe2$code_analyse), function(i){
  
  message("Processing station ", i)
  
  station_thermie <- groupe2_thermie %>%
    filter(code_analyse == i)
  
  station_poissons <- groupe2_poissons %>%
    filter(code_analyse == i)
  
  results_list <- vector("list", length = nrow(station_thermie)) 
  
  # Pour chaque point, vérifier la distance à chaque station et le chemin emprunté 
  for (j in seq_len(nrow(station_thermie))) {
    
    # Récupérer le chemin vers chaque station
    shortest_paths <- st_network_paths(
      network2,
      from = station_thermie[j, ],
      to = station_poissons,
      mode = "all")
    
    # Récupérer la distance vers chaque station
    shortest_distance <- st_network_cost(
      network2,
      from = station_thermie[j, ],
      to = station_poissons,
      direction = "all")
    
    # Transformer sortie en dataframe 
    df_paths <- tibble::tibble(
      from_point_id = as.character(station_thermie$code_analyse[j]),
      to_station = as.character(station_poissons$code_station),
      distance = as.vector(shortest_distance),
      node_path = shortest_paths$node_paths)
    
    # Vérifier si une confluence est présente sur le chemin emprunté
    df_paths$confluence_crossed <- as.character(map_lgl(df_paths$node_path, ~ any(.x %in% confluence_noeuds)))
    df_paths$confluence_count <- map_int(df_paths$node_path, ~ sum(.x %in% confluence_noeuds))
    
    # Récupérer le résultat
    results_list[[j]] <- df_paths
    
  }
  
  dplyr::bind_rows(results_list)
  
})

# Mise en forme du tableau final 2 ----
resultat_brut2 <- dplyr::bind_rows(resultat)

resultat_final2 <- resultat_brut2 |> 
  rename(code_analyse = from_point_id,
         code_station = to_station,
         confluence_franchie = confluence_crossed,
         confluences_total = confluence_count) |> 
  left_join(groupe2) |> 
  rename(code_point_thermie = code_analyse,
         code_wama = code_station,
         code_station_sandre = code_sandre,
         X_poisson = X,
         Y_poisson = Y) |>
  select(code_point_thermie, code_station_sandre, code_wama, distance, confluence_franchie, confluences_total, X_poisson, Y_poisson)  

write.csv2(resultat_final2, "Resultat_20%_problématiques_points_thermie-poissons.csv")
