criar_db <- function(
  sinan,
  smodo,
  regional_bh,
  se_inicio,
  se_fim
) {
  library(sf)
  library(tidyverse)
  library(readxl)
  library(gstat)
  library(data.table)
  # população por quadricula ---------
  quadriculas <- sf::read_sf(
    "quadriculas.gpkg"
  )

  ibge_bh <- sf::read_sf(
    "ibge.gpkg"
  )

  quad_pop <- ibge_bh |>
    st_join(
      quadriculas,
      join = st_intersects
    ) |>
    st_drop_geometry() |>
    group_by(codigo_qua) |>
    summarise(
      pop = sum(total, na.rm = TRUE)
    )

  quadricula_final <- quadriculas |>
    left_join(quad_pop, join_by(codigo_qua)) |>
    select(codigo_qua, nome_regio, codigo_sms, area_de_ab, pop) |>
    mutate(pop = replace_na(pop, 0))

  # casos por quadricula ---------
  casos <- fread(sinan, showProgress = FALSE) |>
    select(SEM_PRI, BUSCA_VE, X, Y) |>
    filter(SEM_PRI >= se_inicio, SEM_PRI <= se_fim) |>
    filter(BUSCA_VE != "Descartado") |>
    drop_na() |>
    st_as_sf(coords = c("X", "Y")) |>
    st_set_crs(31983) |>
    st_transform(crs = 4326)

  quad_casos <- casos |>
    st_join(
      quadricula_final,
      join = st_within
    ) |>
    st_drop_geometry() |>
    group_by(codigo_qua) %>%
    summarise(
      casos = n()
    )

  quad_pop_casos <- quadricula_final |>
    left_join(quad_casos, join_by(codigo_qua)) |>
    mutate(casos = replace_na(casos, 0)) |>
    select(codigo_qua, nome_regio, codigo_sms, area_de_ab, pop, casos)

  # calculando area do poligono ---------
  quad_pop_casos <- quad_pop_casos |>
    mutate(area = as.numeric(st_area(geom)))

  # ovos por quadricula ---------
  se_inicio_ovi <- str_sub(se_inicio, -2) |> as.numeric()
  se_fim_ovi <- str_sub(se_fim, -2) |> as.numeric()

  ovos <- read_excel(smodo) |>
    janitor::clean_names() |>
    select(
      numero_da_armadilha,
      semana_epidemiologica,
      numero_de_ovos,
      coordenada_x,
      coordenada_y
    ) |>
    rename(
      ovitrampa = numero_da_armadilha,
      sem_epi = semana_epidemiologica,
      num_ovos = numero_de_ovos
    ) |>
    filter(sem_epi >= se_inicio_ovi, sem_epi <= se_fim_ovi) |>
    mutate(
      num_ovos = as.numeric(num_ovos),
      ovitrampa = as.character(ovitrampa)
    ) |>
    arrange(ovitrampa, sem_epi) |>
    group_by(ovitrampa, coordenada_x, coordenada_y) |>
    summarise(media_ovos = mean(num_ovos, na.rm = TRUE)) |>
    mutate(
      coordenada_x = as.numeric(str_replace(coordenada_x, ",", ".")),
      coordenada_y = as.numeric(str_replace(coordenada_y, ",", "."))
    ) |>
    drop_na() |>
    st_as_sf(coords = c("coordenada_x", "coordenada_y"), crs = 32723) |>
    st_transform(crs = 4326) |>
    ungroup() |>
    filter(!st_is_empty(geometry))

  ovos_quadricula <- ovos |>
    st_join(quad_pop_casos) |>
    st_drop_geometry() |>
    group_by(codigo_qua) |>
    summarise(media_ovos = mean(media_ovos, na.rm = TRUE))

  quad <- quad_pop_casos |>
    left_join(ovos_quadricula, by = "codigo_qua")

  # IDW apenas nas quadrículas sem valor --------
  ovos_sp <- as(ovos, "Spatial")

  idw_model <- gstat(
    id = "media_ovos",
    formula = media_ovos ~ 1,
    data = ovos_sp
  )

  quad_sem_valor <- quad |> filter(is.na(media_ovos))
  quad_com_valor <- quad |> filter(!is.na(media_ovos))

  if (nrow(quad_sem_valor) > 0) {
    cent_sem <- st_centroid(quad_sem_valor)
    cent_sem_sp <- as(cent_sem, "Spatial")

    idw_result <- predict(idw_model, cent_sem_sp)
    quad_sem_valor$media_ovos <- idw_result$media_ovos.pred
  }

  quad <- bind_rows(quad_com_valor, quad_sem_valor) |>
    arrange(codigo_qua)

  # centroide e seleção final --------
  quad_centroide <- st_centroid(quad)

  coords <- st_coordinates(quad_centroide)
  quad_centroide$lon <- coords[, 1]
  quad_centroide$lat <- coords[, 2]

  quad_final <- quad_centroide |>
    select(
      codigo_qua,
      lon,
      lat,
      pop,
      casos,
      area,
      media_ovos #interpolando onde não existe
    ) |>
    st_drop_geometry() |>
    mutate(
      media_ovos = round(media_ovos, 0),
      area = round(area, 0)
    )

  if (regional_bh == "TODAS") {
    quad_final |>
      write_csv(glue::glue("upr_db_{regional_bh}.csv"))
  } else {
    quadriculas_all <- quadriculas |>
      select(codigo_qua, codigo_sms, area_de_ab, regional_r)

    quad_to_filter <- quad_final |>
      left_join(quadriculas_all, join_by(codigo_qua)) |>
      st_as_sf()

    aa <- sf::read_sf(
      "aa.gpkg") |>
      filter(DISTRITO_S == regional_bh)

    quad_regional <- quad_to_filter %>%
      filter(lengths(st_intersects(., aa)) > 0) |>
      select(
        codigo_qua,
        lon,
        lat,
        pop,
        casos,
        area,
        media_ovos
      ) |>
      st_drop_geometry()

    quad_regional |>
      write_csv(glue::glue("upr_db_{regional_bh}.csv"))
  }
}

criar_db(sinan = "../analises_arboalvo_2026/2026-07-02/DENGUEBH_ATUAL_VE.csv",
se_inicio = 202622, se_fim = 202625, smodo = "../analises_arboalvo_2026/2026-07-02/smodo_22_25_all.xlsx", regional_bh = "CENTRO-SUL")
