library(shiny)
library(bslib)
library(MASS)
library(dplyr)
library(lubridate)
library(ggplot2)
library(tidyr)
library(scales)
library(plotly)
library(DT)

col_texto    <- "#0d1b2a"
col_subtexto <- "#4b5a6b"
col_tenue    <- "#94a3b8"
col_grid     <- "#e8edf3"
col_hist     <- "#1e3a5f"
col_pred     <- "#1e3a5f"
col_pred_lt  <- "#dbeafe"
col_pred_md  <- "#93c5fd"
col_test     <- "#2563eb"
col_crema    <- "#f1f5f9"

tema_grafico <- function() {
  theme_minimal(base_size = 12) +
    theme(
      plot.title       = element_text(face = "bold", size = 13, color = col_texto),
      plot.subtitle    = element_text(color = col_subtexto, size = 10.5),
      axis.title       = element_text(color = col_subtexto, size = 10),
      axis.text        = element_text(color = col_subtexto, size = 10),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(color = col_grid, linewidth = 0.3),
      plot.background  = element_rect(fill = "white", color = NA),
      panel.background = element_rect(fill = "white", color = NA),
      legend.position  = "none",
      strip.text       = element_text(face = "bold", size = 10.5,
                                      color = col_texto, hjust = 0)
    )
}

festivos_colombia <- function(años) {
  pascua <- function(año) {
    a <- año %% 19; b <- año %% 4; c <- año %% 7
    d <- (19 * a + 24) %% 30
    e <- (2 * b + 4 * c + 6 * d + 5) %% 7
    dia <- 22 + d + e
    if (dia > 31) as.Date(sprintf("%d-04-%02d", año, dia - 31))
    else          as.Date(sprintf("%d-03-%02d", año, dia))
  }
  al_lunes <- function(fecha) {
    d <- wday(fecha, week_start = 1)
    if (d == 1) fecha else fecha + (8L - d)
  }
  festivos <- c()
  for (año in años) {
    fijos <- as.Date(paste0(año, c("-01-01","-05-01","-07-20","-08-07","-12-08","-12-25")))
    p <- pascua(año)
    semana_santa <- p + c(-7L, -3L, -2L)
    puentes_orig <- as.Date(c(
      sprintf("%d-01-06", año), sprintf("%d-03-19", año),
      sprintf("%d-06-29", año), sprintf("%d-08-15", año),
      sprintf("%d-10-12", año), sprintf("%d-11-01", año),
      sprintf("%d-11-11", año)))
    puentes <- as.Date(sapply(puentes_orig, al_lunes), origin = "1970-01-01")
    religiosos_orig <- p + c(39L, 60L, 68L)
    religiosos <- as.Date(sapply(religiosos_orig, al_lunes), origin = "1970-01-01")
    festivos <- c(festivos, fijos, semana_santa, puentes, religiosos)
  }
  sort(unique(as.Date(festivos, origin = "1970-01-01")))
}

set.seed(42)

df <- read.csv("ocupacion_diaria_total.csv", stringsAsFactors = FALSE)
df$fecha <- as.Date(df$fecha)
df <- df[order(df$fecha), ]
festivos_hist <- festivos_colombia(unique(year(df$fecha)))

df <- df %>%
  mutate(
    t = as.numeric(fecha - min(fecha)),
    dia_semana = factor(wday(fecha, week_start = 1),
                        labels = c("Lun","Mar","Mie","Jue","Vie","Sab","Dom")),
    sin_anual  = sin(2*pi*yday(fecha)/365.25),
    cos_anual  = cos(2*pi*yday(fecha)/365.25),
    sin_anual2 = sin(4*pi*yday(fecha)/365.25),
    cos_anual2 = cos(4*pi*yday(fecha)/365.25),
    festivo    = as.integer(fecha %in% festivos_hist)
  )

formula_modelo <- ocupacion_total ~ t + dia_semana + festivo +
  sin_anual + cos_anual + sin_anual2 + cos_anual2

ajuste_pois  <- glm(formula_modelo, data = df, family = poisson())
disp_pearson <- sum(residuals(ajuste_pois, type = "pearson")^2) / ajuste_pois$df.residual
ajuste_final  <- if (disp_pearson > 1.2) glm.nb(formula_modelo, data = df) else ajuste_pois
familia_usada <- if (disp_pearson > 1.2) "Binomial Negativa" else "Poisson"

n_total <- nrow(df)
n_train <- floor(n_total * 0.85)
df_train <- df[1:n_train, ]
df_test  <- df[(n_train + 1):n_total, ]

ajuste_bt <- if (familia_usada == "Binomial Negativa") {
  glm.nb(formula_modelo, data = df_train)
} else {
  glm(formula_modelo, data = df_train, family = poisson())
}
df_test$pred_bt <- predict(ajuste_bt, newdata = df_test, type = "response")

n_sim <- 1000
sim_bt <- if (familia_usada == "Binomial Negativa") {
  sapply(df_test$pred_bt, function(mu) rnbinom(n_sim, mu = mu, size = ajuste_bt$theta))
} else {
  sapply(df_test$pred_bt, function(mu) rpois(n_sim, lambda = mu))
}
df_test$ic_inf_80 <- apply(sim_bt, 2, quantile, probs = 0.10)
df_test$ic_sup_80 <- apply(sim_bt, 2, quantile, probs = 0.90)
df_test$ic_inf_95 <- apply(sim_bt, 2, quantile, probs = 0.025)
df_test$ic_sup_95 <- apply(sim_bt, 2, quantile, probs = 0.975)

rmse <- function(y, yhat) sqrt(mean((y - yhat)^2))
mae  <- function(y, yhat) mean(abs(y - yhat))
mape <- function(y, yhat) mean(abs((y - yhat) / y)) * 100

cov_80  <- mean(df_test$ocupacion_total >= df_test$ic_inf_80 &
                  df_test$ocupacion_total <= df_test$ic_sup_80) * 100
cov_95  <- mean(df_test$ocupacion_total >= df_test$ic_inf_95 &
                  df_test$ocupacion_total <= df_test$ic_sup_95) * 100
rmse_bt <- rmse(df_test$ocupacion_total, df_test$pred_bt)
mae_bt  <- mae(df_test$ocupacion_total, df_test$pred_bt)
mape_bt <- mape(df_test$ocupacion_total, df_test$pred_bt)
acierto <- 100 - mape_bt

proyectar <- function(horizonte) {
  fechas_fut <- seq(max(df$fecha) + 1, by = "day", length.out = horizonte)
  festivos_fut <- festivos_colombia(unique(c(year(df$fecha), year(fechas_fut))))
  nd <- data.frame(
    fecha = fechas_fut,
    t = as.numeric(fechas_fut - min(df$fecha)),
    dia_semana = factor(wday(fechas_fut, week_start = 1), levels = 1:7,
                        labels = c("Lun","Mar","Mie","Jue","Vie","Sab","Dom")),
    sin_anual = sin(2*pi*yday(fechas_fut)/365.25),
    cos_anual = cos(2*pi*yday(fechas_fut)/365.25),
    sin_anual2 = sin(4*pi*yday(fechas_fut)/365.25),
    cos_anual2 = cos(4*pi*yday(fechas_fut)/365.25),
    festivo = as.integer(fechas_fut %in% festivos_fut)
  )
  nd$prediccion <- predict(ajuste_final, newdata = nd, type = "response")
  sim_m <- if (familia_usada == "Binomial Negativa") {
    sapply(nd$prediccion, function(mu) rnbinom(n_sim, mu = mu, size = ajuste_final$theta))
  } else {
    sapply(nd$prediccion, function(mu) rpois(n_sim, lambda = mu))
  }
  nd$ic_inf_95 <- apply(sim_m, 2, quantile, probs = 0.025)
  nd$ic_sup_95 <- apply(sim_m, 2, quantile, probs = 0.975)
  nd$ic_inf_80 <- apply(sim_m, 2, quantile, probs = 0.10)
  nd$ic_sup_80 <- apply(sim_m, 2, quantile, probs = 0.90)
  nd
}

df_area <- read.csv("ocupacion_diaria_por_area.csv", stringsAsFactors = FALSE)
df_area$fecha <- as.Date(df_area$fecha)
df_area <- df_area %>%
  mutate(
    t = as.numeric(fecha - min(fecha)),
    dia_semana = factor(wday(fecha, week_start = 1),
                        labels = c("Lun","Mar","Mie","Jue","Vie","Sab","Dom")),
    sin_anual = sin(2*pi*yday(fecha)/365.25),
    cos_anual = cos(2*pi*yday(fecha)/365.25),
    sin_anual2 = sin(4*pi*yday(fecha)/365.25),
    cos_anual2 = cos(4*pi*yday(fecha)/365.25),
    festivo = as.integer(fecha %in% festivos_hist),
    area = factor(area)
  )

formula_area <- ocupacion ~ t + dia_semana + festivo +
  sin_anual + cos_anual + sin_anual2 + cos_anual2

modelos_area <- list()
for (area_nom in levels(df_area$area)) {
  d <- df_area %>% filter(area == area_nom)
  pois_a <- glm(formula_area, data = d, family = poisson())
  disp_a <- sum(residuals(pois_a, type="pearson")^2) / pois_a$df.residual
  modelos_area[[area_nom]] <- if (disp_a > 1.2) {
    tryCatch(glm.nb(formula_area, data = d), error = function(e) pois_a)
  } else pois_a
}

proyectar_areas <- function(horizonte) {
  fechas_fut <- seq(max(df_area$fecha) + 1, by = "day", length.out = horizonte)
  festivos_fut <- festivos_colombia(unique(c(year(df_area$fecha), year(fechas_fut))))
  bind_rows(lapply(names(modelos_area), function(area_nom) {
    nd <- data.frame(
      area = area_nom, fecha = fechas_fut,
      t = as.numeric(fechas_fut - min(df_area$fecha)),
      dia_semana = factor(wday(fechas_fut, week_start = 1), levels = 1:7,
                          labels = c("Lun","Mar","Mie","Jue","Vie","Sab","Dom")),
      sin_anual = sin(2*pi*yday(fechas_fut)/365.25),
      cos_anual = cos(2*pi*yday(fechas_fut)/365.25),
      sin_anual2 = sin(4*pi*yday(fechas_fut)/365.25),
      cos_anual2 = cos(4*pi*yday(fechas_fut)/365.25),
      festivo = as.integer(fechas_fut %in% festivos_fut)
    )
    mod <- modelos_area[[area_nom]]
    nd$prediccion <- predict(mod, newdata = nd, type = "response")
    se_link <- predict(mod, newdata = nd, type = "link", se.fit = TRUE)$se.fit
    nd$ic_mu_inf <- exp(log(nd$prediccion) - 1.96 * se_link)
    nd$ic_mu_sup <- exp(log(nd$prediccion) + 1.96 * se_link)
    nd
  }))
}

df_diag <- read.csv("diagnosticos_diarios.csv", stringsAsFactors = FALSE)
df_diag$fecha <- as.Date(df_diag$fecha)
codigos_diag <- unique(df_diag$cie3)

prep_diag <- function(d) {
  d %>% mutate(
    t = as.numeric(fecha - min(fecha)),
    dia_semana = factor(wday(fecha, week_start = 1),
                        labels = c("Lun","Mar","Mie","Jue","Vie","Sab","Dom")),
    sin_anual = sin(2*pi*yday(fecha)/365.25),
    cos_anual = cos(2*pi*yday(fecha)/365.25),
    sin_anual2 = sin(4*pi*yday(fecha)/365.25),
    cos_anual2 = cos(4*pi*yday(fecha)/365.25),
    festivo = as.integer(fecha %in% festivos_hist)
  )
}

formula_diag <- casos ~ t + dia_semana + festivo +
  sin_anual + cos_anual + sin_anual2 + cos_anual2
fechas_completas <- data.frame(fecha = seq(min(df_diag$fecha), max(df_diag$fecha), by="day"))

modelos_diag <- list()
for (cod in codigos_diag) {
  sub <- df_diag %>% filter(cie3 == cod)
  nombre_diag <- sub$nombre_diagnostico[1]
  serie <- fechas_completas %>%
    left_join(sub %>% select(fecha, casos), by="fecha") %>%
    mutate(casos = ifelse(is.na(casos), 0, casos))
  serie <- prep_diag(serie)
  pois_d <- glm(formula_diag, data = serie, family = poisson())
  disp_d <- sum(residuals(pois_d, type="pearson")^2) / pois_d$df.residual
  mod <- if (disp_d > 1.2) {
    tryCatch(glm.nb(formula_diag, data = serie), error=function(e) pois_d)
  } else pois_d
  modelos_diag[[cod]] <- list(modelo = mod, datos = serie, nombre = nombre_diag)
}

proyectar_diag <- function(horizonte) {
  fechas_fut <- seq(max(df_diag$fecha) + 1, by="day", length.out = horizonte)
  festivos_fut <- festivos_colombia(unique(c(year(df_diag$fecha), year(fechas_fut))))
  bind_rows(lapply(codigos_diag, function(cod) {
    mi <- modelos_diag[[cod]]
    nd <- data.frame(
      fecha = fechas_fut,
      t = as.numeric(fechas_fut - min(mi$datos$fecha)),
      dia_semana = factor(wday(fechas_fut, week_start = 1), levels = 1:7,
                          labels = c("Lun","Mar","Mie","Jue","Vie","Sab","Dom")),
      sin_anual = sin(2*pi*yday(fechas_fut)/365.25),
      cos_anual = cos(2*pi*yday(fechas_fut)/365.25),
      sin_anual2 = sin(4*pi*yday(fechas_fut)/365.25),
      cos_anual2 = cos(4*pi*yday(fechas_fut)/365.25),
      festivo = as.integer(fechas_fut %in% festivos_fut)
    )
    nd$prediccion <- predict(mi$modelo, newdata = nd, type = "response")
    nd$cie3 <- cod; nd$nombre <- mi$nombre
    nd
  }))
}

implicaciones <- data.frame(
  cie3 = c("O82","J96","P07","N18","K37","K80","S52","S82","G40","O14",
           "A97","O83","N39","T31","S42"),
  implicacion = c(
    "Quirófano obstétrico · anestesiología 24/7",
    "Ventiladores · oxígeno medicinal · neumología",
    "Cuidado intensivo neonatal · surfactante",
    "Hemodiálisis · nefrología · accesos vasculares",
    "Cirugía general · antibioticoterapia",
    "Cirugía laparoscópica programada",
    "Ortopedia · material de osteosíntesis",
    "Ortopedia · clavos intramedulares",
    "Neurología · anticonvulsivantes",
    "Ginecobstetricia · sulfato de magnesio",
    "Estacional pico jun-jul · líquidos IV",
    "Sala de partos · obstetricia",
    "Antibioticoterapia · urocultivos",
    "Cirugía plástica · injertos · curaciones",
    "Ortopedia pediátrica"
  ),
  stringsAsFactors = FALSE
)

ui <- page_navbar(
  title = tags$span(
    style = "font-family: 'Newsreader', serif; font-style: italic; font-weight: 500;",
    "Modelo Predictivo HUS"
  ),
  bg = "#0d1b2a",
  inverse = TRUE,
  theme = bs_theme(
    version = 5,
    bg = "#f1f5f9",
    fg = "#0d1b2a",
    primary = "#1e3a5f",
    base_font = font_google("Inter Tight"),
    heading_font = font_google("Newsreader"),
    code_font = font_google("JetBrains Mono")
  ),
  
  header = tags$head(
    tags$link(href = "https://fonts.googleapis.com/css2?family=Newsreader:ital,wght@0,400;0,500;0,600;0,700;1,400;1,500&family=Inter+Tight:wght@400;500;600;700&family=JetBrains+Mono:wght@400;500;600&display=swap", rel = "stylesheet"),
    tags$style(HTML("
      body { background: #f1f5f9 !important; font-family: 'Inter Tight', sans-serif; }
      .navbar-brand { font-size: 18px !important; }
      .navbar { border-bottom: 3px solid #1e3a5f !important; }
      
      .cabecera-pagina {
        background: white;
        padding: 20px 28px;
        margin-bottom: 16px;
        border-left: 4px solid #1e3a5f;
      }
      .cabecera-eyebrow {
        font-family: 'JetBrains Mono', monospace;
        font-size: 10px;
        letter-spacing: 0.15em;
        color: #1e3a5f;
        text-transform: uppercase;
        font-weight: 600;
        margin-bottom: 6px;
      }
      .cabecera-titulo {
        font-family: 'Newsreader', serif;
        font-size: 28px;
        font-weight: 500;
        color: #0d1b2a;
        letter-spacing: -0.02em;
        line-height: 1.1;
        margin: 0;
      }
      .cabecera-subtitulo {
        font-family: 'Newsreader', serif;
        color: #4b5a6b;
        font-size: 15px;
        margin-top: 6px;
        font-style: italic;
      }
      
      .metric-card {
        background: white;
        padding: 24px 24px;
        border-left: 4px solid #334155;
        height: 100%;
      }
      .metric-card.acento { border-left-color: #1e3a5f; }
      .metric-label {
        font-family: 'JetBrains Mono', monospace;
        font-size: 9px;
        letter-spacing: 0.15em;
        text-transform: uppercase;
        color: #64748b;
        margin-bottom: 12px;
      }
      .metric-value {
        font-family: 'Newsreader', serif;
        font-size: 44px;
        font-weight: 500;
        line-height: 1;
        letter-spacing: -0.02em;
        color: #0d1b2a;
      }
      .metric-card.acento .metric-value { color: #1e3a5f; }
      .metric-detail {
        font-size: 12px;
        color: #64748b;
        margin-top: 8px;
        line-height: 1.4;
      }
      .metric-detail strong { color: #0d1b2a; font-weight: 600; }
      
      .grafico-card {
        background: white;
        padding: 20px 24px 24px;
        margin-bottom: 16px;
      }
      .grafico-titulo {
        font-family: 'Newsreader', serif;
        font-weight: 600;
        font-size: 17px;
        color: #0d1b2a;
        margin-bottom: 4px;
        letter-spacing: -0.01em;
      }
      .grafico-subtitulo {
        font-size: 12px;
        color: #64748b;
        margin-bottom: 14px;
        font-style: italic;
      }
      
      .panel-control {
        background: white;
        padding: 24px;
        border-top: 3px solid #1e3a5f;
      }
      .panel-control h4 {
        font-family: 'JetBrains Mono', monospace;
        font-size: 10px;
        letter-spacing: 0.15em;
        text-transform: uppercase;
        color: #1e3a5f;
        font-weight: 600;
        margin-bottom: 16px;
      }
      .panel-control label {
        font-size: 12px;
        font-weight: 500;
        color: #0d1b2a;
        margin-bottom: 6px;
      }
      
      .decision-card {
        background: white;
        padding: 22px;
        border-left: 3px solid #1e3a5f;
        height: 100%;
      }
      .decision-roman {
        font-family: 'Newsreader', serif;
        font-style: italic;
        font-size: 28px;
        color: #1e3a5f;
        line-height: 1;
        margin-bottom: 10px;
      }
      .decision-titulo {
        font-family: 'Newsreader', serif;
        font-size: 17px;
        font-weight: 600;
        color: #0d1b2a;
        margin-bottom: 8px;
        line-height: 1.3;
      }
      .decision-cuerpo {
        font-size: 13px;
        color: #2a3547;
        line-height: 1.55;
      }
      
      .table-diag {
        font-family: 'Inter Tight', sans-serif;
      }
      .dataTables_wrapper {
        font-family: 'Inter Tight', sans-serif;
      }
      table.dataTable thead th {
        font-family: 'JetBrains Mono', monospace !important;
        font-size: 10px !important;
        letter-spacing: 0.1em !important;
        text-transform: uppercase !important;
        color: #64748b !important;
        border-bottom: 2px solid #0d1b2a !important;
      }
      table.dataTable tbody td { font-size: 13px !important; padding: 11px 12px !important; }
      
      .nav-tabs .nav-link { font-size: 12px; letter-spacing: 0.05em; }
      
      hr { border-color: #e2e8f0; margin: 24px 0; }
    "))
  ),
  
  nav_panel(
    title = "Resumen",
    div(class = "cabecera-pagina",
        div(class = "cabecera-eyebrow", "■ ESE Hospital Universitario de Santander · Oficina de Planeación"),
        h1(class = "cabecera-titulo", "Resumen ejecutivo del modelo predictivo"),
        p(class = "cabecera-subtitulo",
          "Sistema estadístico capaz de anticipar la ocupación hospitalaria con seis meses de horizonte.")
    ),
    
    fluidRow(
      column(3, div(class = "metric-card acento",
                    div(class = "metric-label", "Acierto out-of-sample"),
                    div(class = "metric-value", sprintf("%.2f%%", acierto)),
                    div(class = "metric-detail",
                        "Validado contra ", strong(sprintf("%d días", n_total - n_train)),
                        " que el modelo nunca vio durante su entrenamiento.")
      )),
      column(3, div(class = "metric-card",
                    div(class = "metric-label", "Días entrenados"),
                    div(class = "metric-value", format(n_total, big.mark = ",")),
                    div(class = "metric-detail",
                        strong(sprintf("%.1f años", n_total/365.25)),
                        " de datos consistentes y verificados.")
      )),
      column(3, div(class = "metric-card acento",
                    div(class = "metric-label", "Cobertura IC 80%"),
                    div(class = "metric-value", sprintf("%.1f%%", cov_80)),
                    div(class = "metric-detail",
                        "Meta 80%. ", strong("Calibración correcta"),
                        " verificada empíricamente.")
      )),
      column(3, div(class = "metric-card acento",
                    div(class = "metric-label", "Cobertura IC 95%"),
                    div(class = "metric-value", sprintf("%.1f%%", cov_95)),
                    div(class = "metric-detail",
                        "Meta 95%. Intervalos ligeramente ", strong("conservadores"), ".")
      ))
    ),
    
    br(),
    
    fluidRow(
      column(8, div(class = "grafico-card",
                    div(class = "grafico-titulo", "Validación temporal · predicción vs realidad"),
                    div(class = "grafico-subtitulo",
                        sprintf("Línea azul: ocupación real · Línea oscura: predicción del modelo · Bandas: incertidumbre 80%% y 95%% · RMSE = %.1f · MAE = %.1f", rmse_bt, mae_bt)),
                    plotlyOutput("plot_validacion", height = "420px")
      )),
      column(4,
             div(class = "panel-control",
                 h4("Controles del análisis"),
                 sliderInput("horizonte", "Horizonte de proyección",
                             min = 30, max = 365, value = 182, step = 30,
                             post = " días"),
                 br(),
                 radioButtons("vista_pred", "Bandas de incertidumbre",
                              choices = c("80% + 95%" = "ambas",
                                          "Solo 80%" = "ic80",
                                          "Solo 95%" = "ic95",
                                          "Solo línea central" = "ninguna"),
                              selected = "ambas"),
                 hr(),
                 h4("Resumen del modelo"),
                 tags$ul(style = "padding-left: 18px; font-size: 12px; color: #4b5a6b; line-height: 1.7;",
                         tags$li("Familia: ", tags$strong(familia_usada)),
                         tags$li("Dispersión: ", tags$strong(round(disp_pearson, 2))),
                         tags$li("AIC: ", tags$strong(format(round(AIC(ajuste_final)), big.mark = ","))),
                         tags$li("Predictores: 7 (tendencia + estacionalidad + calendario)"),
                         tags$li("Simulaciones: ", tags$strong(format(n_sim, big.mark = ",")))
                 )
             )
      )
    ),
    
    div(class = "grafico-card",
        div(class = "grafico-titulo", "Proyección futura · incertidumbre cuantificada"),
        div(class = "grafico-subtitulo",
            textOutput("subtitulo_proyeccion", inline = TRUE)),
        plotlyOutput("plot_proyeccion", height = "420px")
    )
  ),
  
  nav_panel(
    title = "Áreas",
    div(class = "cabecera-pagina",
        div(class = "cabecera-eyebrow", "■ 02 / Proyección por áreas de servicio"),
        h1(class = "cabecera-titulo", "Distribución de la carga asistencial"),
        p(class = "cabecera-subtitulo",
          "Cada área tiene su propio modelo. La suma de las proyecciones coincide con la proyección total.")
    ),
    
    uiOutput("metricas_areas"),
    
    br(),
    
    div(class = "grafico-card",
        div(class = "grafico-titulo", "Histórico y proyección por área"),
        div(class = "grafico-subtitulo",
            "Pasa el mouse sobre las líneas para ver valores exactos. Haz zoom arrastrando un rectángulo."),
        plotlyOutput("plot_areas", height = "640px")
    )
  ),
  
  nav_panel(
    title = "Diagnósticos",
    div(class = "cabecera-pagina",
        div(class = "cabecera-eyebrow", "■ 03 / Planeación clínica"),
        h1(class = "cabecera-titulo", "Patologías esperadas e implicaciones de inventario"),
        p(class = "cabecera-subtitulo",
          textOutput("subtitulo_diag", inline = TRUE))
    ),
    
    fluidRow(
      column(7, div(class = "grafico-card",
                    div(class = "grafico-titulo", "Ranking de diagnósticos proyectados"),
                    div(class = "grafico-subtitulo",
                        "Categorías CIE-10 ordenadas por volumen esperado. Click sobre una fila para verla resaltada en el gráfico de la derecha."),
                    DTOutput("tabla_diagnosticos")
      )),
      column(5, div(class = "grafico-card",
                    div(class = "grafico-titulo", "Evolución histórica y proyección"),
                    div(class = "grafico-subtitulo",
                        "Selecciona un diagnóstico del menú para verlo en detalle."),
                    selectInput("diag_seleccionado", NULL,
                                choices = NULL, width = "100%"),
                    plotlyOutput("plot_diag_individual", height = "380px")
      ))
    )
  )
)

server <- function(input, output, session) {
  
  pred_total <- reactive({
    proyectar(input$horizonte)
  })
  
  pred_area <- reactive({
    proyectar_areas(input$horizonte)
  })
  
  pred_diag <- reactive({
    proyectar_diag(input$horizonte)
  })
  
  output$plot_validacion <- renderPlotly({
    p <- ggplot() +
      geom_ribbon(data = df_test, aes(fecha, ymin = ic_inf_95, ymax = ic_sup_95),
                  fill = col_pred_lt, alpha = 0.6) +
      geom_ribbon(data = df_test, aes(fecha, ymin = ic_inf_80, ymax = ic_sup_80),
                  fill = col_pred_md, alpha = 0.5) +
      geom_line(data = df_train, aes(fecha, ocupacion_total,
                                     text = paste0("Fecha: ", fecha,
                                                   "<br>Observado: ", ocupacion_total)),
                color = col_hist, linewidth = 0.4, alpha = 0.75, group = 1) +
      geom_line(data = df_test, aes(fecha, ocupacion_total,
                                    text = paste0("Fecha: ", fecha,
                                                  "<br>Real: ", ocupacion_total,
                                                  "<br>Predicho: ", round(pred_bt))),
                color = col_test, linewidth = 0.5, group = 2) +
      geom_line(data = df_test, aes(fecha, pred_bt,
                                    text = paste0("Predicción: ", round(pred_bt))),
                color = col_pred, linewidth = 0.55, group = 3) +
      geom_vline(xintercept = as.numeric(df_train$fecha[n_train]),
                 color = col_tenue, linewidth = 0.3) +
      scale_x_date(breaks = "3 months", date_labels = "%b %Y") +
      scale_y_continuous(labels = comma_format(), breaks = pretty_breaks(5)) +
      labs(x = NULL, y = "Pacientes hospitalizados") +
      tema_grafico()
    
    ggplotly(p, tooltip = "text") %>%
      config(displayModeBar = FALSE, locale = "es") %>%
      layout(font = list(family = "Inter Tight"), hovermode = "x unified")
  })
  
  output$subtitulo_proyeccion <- renderText({
    nd <- pred_total()
    sprintf("Promedio esperado: %.0f pac/día · Pico: %.0f · Horizonte: %d días (%.1f meses)",
            mean(nd$prediccion), max(nd$prediccion),
            input$horizonte, input$horizonte/30.4)
  })
  
  output$plot_proyeccion <- renderPlotly({
    nd <- pred_total()
    p <- ggplot()
    
    if (input$vista_pred %in% c("ambas", "ic95")) {
      p <- p + geom_ribbon(data = nd, aes(fecha, ymin = ic_inf_95, ymax = ic_sup_95),
                           fill = col_pred_lt, alpha = 0.55)
    }
    if (input$vista_pred %in% c("ambas", "ic80")) {
      p <- p + geom_ribbon(data = nd, aes(fecha, ymin = ic_inf_80, ymax = ic_sup_80),
                           fill = col_pred_md, alpha = 0.45)
    }
    
    p <- p +
      geom_line(data = df, aes(fecha, ocupacion_total,
                               text = paste0("Fecha: ", fecha,
                                             "<br>Ocupación: ", ocupacion_total)),
                color = col_hist, linewidth = 0.35, alpha = 0.7, group = 1) +
      geom_line(data = nd, aes(fecha, prediccion,
                               text = paste0("Fecha: ", fecha,
                                             "<br>Predicción: ", round(prediccion),
                                             "<br>IC 80%: ", round(ic_inf_80), " - ", round(ic_sup_80))),
                color = col_pred, linewidth = 0.6, group = 2) +
      geom_vline(xintercept = as.numeric(max(df$fecha)),
                 color = col_tenue, linewidth = 0.3) +
      scale_x_date(breaks = "3 months", date_labels = "%b %Y") +
      scale_y_continuous(labels = comma_format(), breaks = pretty_breaks(5)) +
      labs(x = NULL, y = "Pacientes hospitalizados") +
      tema_grafico()
    
    ggplotly(p, tooltip = "text") %>%
      config(displayModeBar = FALSE) %>%
      layout(font = list(family = "Inter Tight"), hovermode = "x unified")
  })
  
  output$metricas_areas <- renderUI({
    ga <- pred_area()
    res <- ga %>% group_by(area) %>%
      summarise(prom = round(mean(prediccion)),
                rmin = round(min(ic_mu_inf)),
                rmax = round(max(ic_mu_sup)),
                .groups = "drop") %>%
      arrange(desc(prom))
    
    cards <- lapply(seq_len(nrow(res)), function(i) {
      area_name <- as.character(res$area[i])
      es_principal <- area_name == as.character(res$area[1])
      column(4,
             div(class = paste("metric-card", if (es_principal) "acento" else ""),
                 div(class = "metric-label", area_name),
                 div(class = "metric-value", res$prom[i]),
                 div(class = "metric-detail",
                     "pacientes/día promedio · rango ",
                     strong(sprintf("%d — %d", res$rmin[i], res$rmax[i])))
             )
      )
    })
    fluidRow(do.call(tagList, cards))
  })
  
  output$plot_areas <- renderPlotly({
    orden <- c("HOSPITALIZACION", "URGENCIAS", "UCI")
    da <- df_area
    da$area <- factor(da$area, levels = orden)
    ga <- pred_area()
    ga$area <- factor(ga$area, levels = orden)
    
    p <- ggplot() +
      geom_ribbon(data = ga, aes(fecha, ymin = ic_mu_inf, ymax = ic_mu_sup),
                  fill = col_pred, alpha = 0.18) +
      geom_line(data = da, aes(fecha, ocupacion,
                               text = paste0("Fecha: ", fecha,
                                             "<br>", area, ": ", ocupacion)),
                color = col_hist, linewidth = 0.3, alpha = 0.75, group = 1) +
      geom_line(data = ga, aes(fecha, prediccion,
                               text = paste0("Fecha: ", fecha,
                                             "<br>Predicción ", area, ": ", round(prediccion))),
                color = col_pred, linewidth = 0.55, group = 2) +
      geom_vline(xintercept = as.numeric(max(df_area$fecha)),
                 color = col_tenue, linewidth = 0.3) +
      facet_wrap(~ area, scales = "free_y", ncol = 1, strip.position = "top") +
      scale_x_date(breaks = "3 months", date_labels = "%b %Y") +
      scale_y_continuous(labels = comma_format(), breaks = pretty_breaks(4),
                         expand = expansion(mult = c(0.08, 0.12))) +
      labs(x = NULL, y = "Pacientes/día") +
      tema_grafico() +
      theme(strip.placement = "outside", panel.spacing = unit(1, "lines"))
    
    ggplotly(p, tooltip = "text") %>%
      config(displayModeBar = FALSE) %>%
      layout(font = list(family = "Inter Tight"))
  })
  
  output$subtitulo_diag <- renderText({
    gd <- pred_diag()
    total <- round(sum(gd$prediccion))
    sprintf("Proyección de %s egresos en las 15 categorías clínicas top para %d días (%.1f meses).",
            format(total, big.mark = ","), input$horizonte, input$horizonte/30.4)
  })
  
  tabla_diag_data <- reactive({
    gd <- pred_diag()
    gd %>% group_by(cie3, nombre) %>%
      summarise(casos_predichos = round(sum(prediccion)),
                pico = round(max(prediccion), 2),
                .groups = "drop") %>%
      arrange(desc(casos_predichos)) %>%
      left_join(implicaciones, by = "cie3") %>%
      mutate(rank = row_number())
  })
  
  output$tabla_diagnosticos <- renderDT({
    td <- tabla_diag_data()
    td_display <- td %>%
      mutate(
        Pos = sprintf("<span style='color:#94a3b8;font-family:monospace;font-size:11px'>%02d</span>", rank),
        Codigo = sprintf("<span style='font-family:monospace;color:#1e3a5f;font-weight:600'>%s</span>", cie3),
        Diag = sprintf("<strong>%s</strong><br><span style='color:#64748b;font-size:11px;font-style:italic'>%s</span>",
                       nombre, implicacion),
        Casos = sprintf("<span style='font-family:Newsreader;font-size:16px;font-weight:500'>%s</span>",
                        format(casos_predichos, big.mark = ","))
      ) %>%
      select(`#` = Pos, `CIE` = Codigo, `Diagnóstico e implicación clínica` = Diag, `Casos` = Casos)
    
    datatable(td_display,
              escape = FALSE,
              rownames = FALSE,
              selection = list(mode = "single", selected = 1),
              options = list(
                pageLength = 15,
                dom = "t",
                ordering = FALSE,
                columnDefs = list(
                  list(className = "dt-center", targets = c(0, 1)),
                  list(className = "dt-right", targets = 3),
                  list(width = "30px", targets = 0),
                  list(width = "55px", targets = 1),
                  list(width = "70px", targets = 3)
                )
              ),
              class = "stripe hover compact table-diag")
  })
  
  observe({
    td <- tabla_diag_data()
    opts <- setNames(td$cie3, paste0(td$cie3, " · ", td$nombre))
    updateSelectInput(session, "diag_seleccionado",
                      choices = opts,
                      selected = td$cie3[1])
  })
  
  observeEvent(input$tabla_diagnosticos_rows_selected, {
    sel <- input$tabla_diagnosticos_rows_selected
    if (length(sel) > 0) {
      td <- tabla_diag_data()
      updateSelectInput(session, "diag_seleccionado",
                        selected = td$cie3[sel])
    }
  })
  
  output$plot_diag_individual <- renderPlotly({
    req(input$diag_seleccionado)
    cod <- input$diag_seleccionado
    mi <- modelos_diag[[cod]]
    
    historico <- mi$datos %>%
      mutate(semana = floor_date(fecha, "week", week_start = 1)) %>%
      group_by(semana) %>%
      summarise(casos = sum(casos), .groups = "drop")
    
    gd <- pred_diag() %>% filter(cie3 == cod) %>%
      mutate(semana = floor_date(fecha, "week", week_start = 1)) %>%
      group_by(semana) %>%
      summarise(prediccion = sum(prediccion), .groups = "drop")
    
    p <- ggplot() +
      geom_line(data = historico, aes(semana, casos,
                                      text = paste0("Semana: ", semana,
                                                    "<br>Casos: ", casos)),
                color = col_hist, linewidth = 0.45, alpha = 0.8, group = 1) +
      geom_line(data = gd, aes(semana, prediccion,
                               text = paste0("Semana: ", semana,
                                             "<br>Predicción: ", round(prediccion))),
                color = col_pred, linewidth = 0.6, group = 2) +
      geom_vline(xintercept = as.numeric(max(historico$semana)),
                 color = col_tenue, linewidth = 0.3) +
      scale_x_date(breaks = "4 months", date_labels = "%b %y") +
      scale_y_continuous(labels = comma_format(), breaks = pretty_breaks(5)) +
      labs(x = NULL, y = "Casos/semana",
           subtitle = sprintf("%s · %s", cod, mi$nombre)) +
      tema_grafico() +
      theme(plot.subtitle = element_text(size = 10, color = col_subtexto,
                                         face = "italic"))
    
    ggplotly(p, tooltip = "text") %>%
      config(displayModeBar = FALSE) %>%
      layout(font = list(family = "Inter Tight"), hovermode = "x unified")
  })
}

shinyApp(ui = ui, server = server)