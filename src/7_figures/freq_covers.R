source("src/global.R")

# rast_cover = rast("data/cache/3_gis/2_gen_cover_rasters/rast_cover_2020_clean_strata_4.tif")
rast_cover = rast("data/cache/3_gis/2_gen_cover_rasters/rast_cover_2020_clean_strata_5.tif")

{
  # Union the planning units and convert to SpatVector
  lpu_union <- st_union(landscape_planning_units) |> vect()
  
  # Mask raster to the unioned planning units
  rast_masked <- mask(crop(rast_cover, lpu_union), lpu_union)
  
  # Get frequency table
  freq_table <- freq(rast_masked)
  
  # Calculate percentages
  freq_table$percent <- freq_table$count / sum(freq_table$count) * 100
  
  print(freq_table, digits = 2)
}

wadnr_patch_sf = st_read('data/environment/GIS Data/Forest Development Strata/AgeStrataFixedDIS_RSFRIS20200130.shp') %>%
  st_transform(crs_m) %>% clean_names() %>% mutate(stratum = str_to_lower(stratum)) %>% rename(wadnr_patch_stratum = stratum)
wadnr_patch_sf$wadnr_patch_stratum[wadnr_patch_sf$wadnr_patch_stratum == "initiation"] = stages_3[['class']][1]
wadnr_patch_sf$wadnr_patch_stratum[wadnr_patch_sf$wadnr_patch_stratum == "canclose"]   = stages_3[['class']][1] # redefine canclose to initiation
wadnr_patch_sf$wadnr_patch_stratum[wadnr_patch_sf$wadnr_patch_stratum == "stemex"]     = stages_3[['class']][2]
wadnr_patch_sf$wadnr_patch_stratum[wadnr_patch_sf$wadnr_patch_stratum == "mature"]     = stages_3[['class']][3]

wadnr_patch_sf |>
  filter(wadnr_patch_stratum == "standinit") |>
  st_cast("POLYGON") |>                        # split multipolygon into individual polygons
  mutate(area_km2 = st_area(geometry) |> units::set_units(km^2)) |>
  summarise(min_km2 = min(area_km2),
            mean_km2 = mean(area_km2),
            median_km2 = median(area_km2),
            max_km2 = max(area_km2))

wadnr_patch_sf |>
  filter(wadnr_patch_stratum == "mature") |>
  st_cast("POLYGON") |>                        # split multipolygon into individual polygons
  mutate(area_km2 = st_area(geometry) |> units::set_units(km^2)) |>
  summarise(min_km2 = min(area_km2),
            mean_km2 = mean(area_km2),
            median_km2 = median(area_km2),
            max_km2 = max(area_km2))

poly_thinning_treatment = st_read('data/environment/GIS Data/Forest Development Strata/ThinAfter94NoHarvSinceClipByInitBuf3.shp') %>% 
  st_transform(crs_m) %>% select(TECHNIQUE_, FMA_DT, FMA_STATUS) %>% janitor::clean_names() %>%
  mutate(technique = technique %>% str_to_lower(), fma_status = fma_status %>% str_to_lower()) %>%
  rename(thinning_treatment = technique, thinning_status = fma_status, thinning_date = fma_dt)
