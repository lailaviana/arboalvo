# ---------------------------------------------------------------------
# Gerador de base por quadrícula: população, casos (SINAN) e ovos (SMODO)
# ---------------------------------------------------------------------

library(shiny)
library(DT)
library(sf)
library(readxl)
library(data.table)
library(gstat)
library(tidyverse)

downloadButton <- function(...) {
  tag <- shiny::downloadButton(...)
  tag$attribs$download <- NULL
  tag
}

options(shiny.maxRequestSize = 300 * 1024^2) # 300 MB

# ---------------------------------------------------------------------
# Dados fixos
# ---------------------------------------------------------------------

quadriculas <- read_sf("quadriculas.gpkg")
quad_geo <- quadriculas |> select(codigo_qua) # só código + geometria

ibge_bh <- read_sf("ibge.gpkg")

# população por quadrícula
quad_pop <- ibge_bh |>
  st_join(quad_geo, join = st_intersects) |>
  st_drop_geometry() |>
  group_by(codigo_qua) |>
  summarise(pop = sum(total, na.rm = TRUE))

# áreas de abrangência (regionais)
aa <- read_sf("aa.gpkg") |> st_transform(st_crs(quad_geo))
regionais <- sort(unique(aa$DISTRITO_S))

# centroides e área de cada quadrícula (dependem só da geometria)
centroides <- suppressWarnings(st_centroid(quad_geo))
coords <- st_coordinates(centroides)

quad_base <- quadriculas |>
  st_drop_geometry() |>
  select(codigo_qua) |>
  left_join(quad_pop, join_by(codigo_qua)) |>
  mutate(
    pop = replace_na(pop, 0),
    lon = coords[, 1],
    lat = coords[, 2],
    area = as.numeric(st_area(quad_geo))
  )

# ---------------------------------------------------------------------
# Função principal
# ---------------------------------------------------------------------

criar_db <- function(sinan, smodo, regional_bh, se_inicio, se_fim) {

  # casos por quadrícula --------
  cols_sinan <- c("SEM_PRI", "BUSCA_VE", "X", "Y")
  faltando <- setdiff(cols_sinan, names(fread(sinan, nrows = 0)))
  if (length(faltando) > 0) {
    stop("Colunas ausentes no SINAN: ", paste(faltando, collapse = ", "))
  }

  casos <- fread(sinan, select = cols_sinan, showProgress = FALSE) |>
    as_tibble() |>
    filter(SEM_PRI >= se_inicio, SEM_PRI <= se_fim) |>
    filter(BUSCA_VE != "Descartado") |>
    drop_na()

  if (!is.numeric(casos$X) || !is.numeric(casos$Y)) {
    stop("As colunas X e Y do SINAN precisam ser numéricas (coordenadas UTM).")
  }
  if (nrow(casos) == 0) {
    stop("Nenhum caso (não descartado e com coordenadas) no período informado.")
  }

  quad_casos <- casos |>
    st_as_sf(coords = c("X", "Y"), crs = 31983) |>
    st_transform(4326) |>
    st_join(quad_geo, join = st_within) |>
    st_drop_geometry() |>
    count(codigo_qua, name = "casos") |>
    filter(!is.na(codigo_qua))

  # ovos por quadrícula --------
  # o SMODO é filtrado só pelo número da semana (sem o ano)
  se_ini_ovi <- se_inicio %% 100
  se_fim_ovi <- se_fim %% 100

  ovos_raw <- read_excel(smodo) |> janitor::clean_names()

  cols_ovos <- c(
    "numero_da_armadilha", "semana_epidemiologica", "numero_de_ovos",
    "coordenada_x", "coordenada_y"
  )
  faltando <- setdiff(cols_ovos, names(ovos_raw))
  if (length(faltando) > 0) {
    stop("Colunas ausentes no SMODO: ", paste(faltando, collapse = ", "))
  }

  ovos <- ovos_raw |>
    select(all_of(cols_ovos)) |>
    rename(
      ovitrampa = numero_da_armadilha,
      sem_epi = semana_epidemiologica,
      num_ovos = numero_de_ovos
    ) |>
    mutate(sem_epi = as.numeric(sem_epi)) |>
    filter(sem_epi >= se_ini_ovi, sem_epi <= se_fim_ovi) |>
    mutate(
      num_ovos = as.numeric(num_ovos),
      ovitrampa = as.character(ovitrampa)
    ) |>
    arrange(ovitrampa, sem_epi) |>
    group_by(ovitrampa, coordenada_x, coordenada_y) |>
    summarise(media_ovos = mean(num_ovos, na.rm = TRUE), .groups = "drop") |>
    mutate(
      coordenada_x = as.numeric(str_replace(coordenada_x, ",", ".")),
      coordenada_y = as.numeric(str_replace(coordenada_y, ",", "."))
    ) |>
    drop_na() |>
    st_as_sf(coords = c("coordenada_x", "coordenada_y"), crs = 32723) |>
    st_transform(4326) |>
    filter(!st_is_empty(geometry))

  if (nrow(ovos) == 0) {
    stop("Nenhuma ovitrampa com dados e coordenadas válidos nas semanas informadas.")
  }

  ovos_quadricula <- ovos |>
    st_join(quad_geo) |>
    st_drop_geometry() |>
    group_by(codigo_qua) |>
    summarise(media_ovos = mean(media_ovos, na.rm = TRUE), .groups = "drop") |>
    filter(!is.na(codigo_qua))

  # junta tudo --------
  base <- quad_base |>
    left_join(quad_casos, by = "codigo_qua") |>
    mutate(casos = replace_na(casos, 0L)) |>
    left_join(ovos_quadricula, by = "codigo_qua")

  # IDW apenas nas quadrículas sem valor --------
  sem_valor <- is.na(base$media_ovos)

  if (any(sem_valor)) {
    idw_model <- gstat(
      id = "media_ovos",
      formula = media_ovos ~ 1,
      data = as(ovos, "Spatial")
    )

    cent_sem <- centroides[match(base$codigo_qua[sem_valor], centroides$codigo_qua), ]
    idw_result <- predict(idw_model, as(cent_sem, "Spatial"))
    base$media_ovos[sem_valor] <- idw_result$media_ovos.pred
  }

  # seleção final --------
  out <- base |>
    arrange(codigo_qua) |>
    transmute(
      codigo_qua, lon, lat, pop, casos,
      area = round(area, 0),
      media_ovos = round(media_ovos, 0)
    )

  # filtro por regional: quadrículas que intersectam a área de abrangência
  if (regional_bh != "TODAS") {
    aa_reg <- aa |> filter(DISTRITO_S == regional_bh)
    dentro <- lengths(st_intersects(quad_geo, aa_reg)) > 0
    out <- out |> filter(codigo_qua %in% quad_geo$codigo_qua[dentro])
  }

  out
}

# ---------------------------------------------------------------------
# Interface
# ---------------------------------------------------------------------

# campo de texto livre, sem valor inicial, exemplo ou sugestões do navegador
campo_semana <- function(id, label) {
  htmltools::tagQuery(textInput(id, label, value = ""))$
    find("input")$
    addAttrs(autocomplete = "off")$
    allTags()
}

ui <- fluidPage(
  titlePanel("Gerar Banco de Dados para o SATSCAN"),

  sidebarLayout(
    sidebarPanel(
      fileInput("sinan", "Arquivo SINAN (.csv):", accept = ".csv", ),
      fileInput("smodo", "Arquivo SMODO (.xlsx):", accept = ".xlsx"),
      selectInput("regional", "Regional:", choices = c("TODAS", regionais)),
      campo_semana("se_inicio", "Semana epidemiológica inicial (AAAASS):"),
      campo_semana("se_fim", "Semana epidemiológica final (AAAASS):"),
      actionButton("gerar", "Gerar base"),
      br(), br(),
      downloadButton("baixar", "Baixar .csv")
    ),

    mainPanel(
      textOutput("resumo"),
      br(),
      DTOutput("previa")
    )
  )
)

# ---------------------------------------------------------------------
# Servidor
# ---------------------------------------------------------------------

server <- function(input, output, session) {

  base <- eventReactive(input$gerar, {

    # as semanas chegam como texto; AAAA + semana de 01 a 53
    ini_txt <- str_squish(input$se_inicio)
    fim_txt <- str_squish(input$se_fim)
    formato_ok <- function(x) str_detect(x, "^\\d{4}(0[1-9]|[1-4]\\d|5[0-3])$")

    msg <- case_when(
      is.null(input$sinan) ~ "Selecione o arquivo SINAN.",
      is.null(input$smodo) ~ "Selecione o arquivo SMODO.",
      !formato_ok(ini_txt) | !formato_ok(fim_txt) ~
        "Informe as semanas no formato AAAASS (6 dígitos).",
      as.integer(ini_txt) > as.integer(fim_txt) ~
        "A semana inicial deve ser menor ou igual à final.",
      substr(ini_txt, 1, 4) != substr(fim_txt, 1, 4) ~
        "Use semanas do mesmo ano: o SMODO é filtrado apenas pelo número da semana.",
      TRUE ~ NA_character_
    )

    if (!is.na(msg)) {
      showNotification(msg, type = "warning")
      return(NULL)
    }

    dados <- withProgress(message = "Processando...", value = 0.5, {
      tryCatch(
        criar_db(
          sinan = input$sinan$datapath,
          smodo = input$smodo$datapath,
          regional_bh = input$regional,
          se_inicio = as.integer(ini_txt),
          se_fim = as.integer(fim_txt)
        ),
        error = function(e) {
          showNotification(conditionMessage(e), type = "error", duration = NULL)
          NULL
        }
      )
    })

    if (is.null(dados)) return(NULL)
    list(dados = dados, regional = input$regional)
  })

  output$resumo <- renderText({
    b <- req(base())$dados
    paste0(nrow(b), " quadrículas | ", sum(b$casos), " casos")
  })

  output$previa <- renderDT({
    datatable(
      req(base())$dados,
      rownames = FALSE,
      options = list(
        pageLength = 20,
        lengthMenu = c(10, 20, 50, 100),
        # textos em português embutidos (a versão por URL depende de CDN)
        language = list(
          search = "Buscar:",
          lengthMenu = "Mostrar _MENU_ linhas",
          info = "_START_ a _END_ de _TOTAL_ linhas",
          infoEmpty = "Nenhuma linha",
          infoFiltered = "(filtrado de _MAX_ linhas)",
          zeroRecords = "Nenhum registro encontrado",
          paginate = list(
            first = "Primeira", previous = "Anterior",
            `next` = "Próxima", last = "Última"
          )
        )
      )
    ) |>
      formatRound(c("lon", "lat"), 6)
  })

  output$baixar <- downloadHandler(
    filename = function() paste0("upr_db_", req(base())$regional, ".csv"),
    content = function(file) write_csv(req(base())$dados, file)
  )
}

shinyApp(ui, server)
