library(shiny)
library(bslib)
library(leaflet)
library(terra)
library(ncdf4)

# --- 1. LOAD ORIGINAL NETCDF FILES & METADATA ONCE AT STARTUP ---
nc_file     <- "quebec_drought_indices_cal_1970_2020.nc"
params_file <- "drought_dist_params_1970_2020.nc"
meteo_file  <- "era5_land_qc_monthly.nc"

index_choices <- c(
  "Standardized Precipitation Index (SPI)" = "spi",
  "Standardized Precip-Evapotranspiration Index (SPEI)" = "spei",
  "Standardized Melt & Rainfall Index (SMRI)" = "smri",
  "Standardized Water Balance Index (SWBI)" = "swbi"
)

scale_choices <- c(
  "1-Month"  = "1",
  "3-Month"  = "3",
  "6-Month"  = "6",
  "12-Month" = "12"
)

map_layer_choices <- list(
  "Drought Indices (Z-score)" = c(
    "SPI-1" = "idx:spi_1", "SPI-3" = "idx:spi_3", "SPI-6" = "idx:spi_6", "SPI-12" = "idx:spi_12",
    "SPEI-1" = "idx:spei_1", "SPEI-3" = "idx:spei_3", "SPEI-6" = "idx:spei_6", "SPEI-12" = "idx:spei_12",
    "SMRI-1" = "idx:smri_1", "SMRI-3" = "idx:smri_3", "SMRI-6" = "idx:smri_6", "SMRI-12" = "idx:smri_12",
    "SWBI-1" = "idx:swbi_1", "SWBI-3" = "idx:swbi_3", "SWBI-6" = "idx:swbi_6", "SWBI-12" = "idx:swbi_12"
  ),
  "Climate Variables" = c(
    "Mean Temp (t2m, °C)" = "met:t2m",
    "Min Temp (t2m_min, °C)" = "met:t2m_min",
    "Max Temp (t2m_max, °C)" = "met:t2m_max",
    "Dewpoint Temp (d2m, °C)" = "met:d2m",
    "Total Precip (tp, mm)" = "met:tp",
    "Snowfall (sf, mm SWE)" = "met:sf",
    "Priestley-Taylor PET (pet_pt, mm)" = "met:pet_pt",
    "HBV-EC Snowmelt (snowmelt, mm)" = "met:snowmelt",
    "Liquid Runoff Input (snow_runoff, mm)" = "met:snow_runoff",
    "Snow Water Equiv. (swe, mm)" = "met:swe",
    "Solar Radiation (ssrd, MJ/m²)" = "met:ssrd",
    "Surface Pressure (sp, kPa)" = "met:sp",
    "Forecast Albedo (fal, 0-1)" = "met:fal"
  )
)

meteo_choices <- c(
  "Mean 2m Temperature (t2m, °C)" = "t2m",
  "Min 2m Temperature (t2m_min, °C)" = "t2m_min",
  "Max 2m Temperature (t2m_max, °C)" = "t2m_max",
  "Dewpoint Temperature (d2m, °C)" = "d2m",
  "Total Precipitation (tp, mm)" = "tp",
  "Snowfall (sf, mm SWE)" = "sf",
  "Priestley-Taylor PET (pet_pt, mm)" = "pet_pt",
  "HBV-EC Snowmelt (snowmelt, mm)" = "snowmelt",
  "Liquid Runoff Input (snow_runoff, mm)" = "snow_runoff",
  "Snow Water Equivalent (swe, mm)" = "swe",
  "Solar Radiation (ssrd, MJ/m²)" = "ssrd",
  "Surface Pressure (sp, kPa)" = "sp",
  "Forecast Albedo (fal, 0-1)" = "fal"
)

meteo_short_labels <- c(
  t2m = "Tmean (°C)",
  t2m_min = "Tmin (°C)",
  t2m_max = "Tmax (°C)",
  d2m = "Tdew (°C)",
  tp = "Precip (mm)",
  sf = "Snowfall (mm)",
  pet_pt = "PET (mm)",
  snowmelt = "Snowmelt (mm)",
  snow_runoff = "Runoff Input (mm)",
  swe = "SWE (mm)",
  ssrd = "Solar Rad (MJ/m²)",
  sp = "Pressure (kPa)",
  fal = "Albedo (-)"
)
# --- 0. RESOLVE GIT LFS POINTERS ON POSIT CONNECT CLOUD ---
fetch_lfs_if_pointer <- function(fname) {
  if (!file.exists(fname) || file.info(fname)$size < 10000) {
    base_url <- paste(
      "https:/",
      "github.com",
      "gbastienbeaudet",
      "quebec-drought-indices",
      "raw",
      "main",
      fname,
      sep = "/"
    )
    options(timeout = 600)
    download.file(base_url, destfile = fname, mode = "wb", quiet = TRUE)
  }
}

fetch_lfs_if_pointer("quebec_drought_indices_cal_1970_2020.nc")
fetch_lfs_if_pointer("drought_dist_params_1970_2020.nc")
fetch_lfs_if_pointer("era5_land_qc_monthly.nc")

ref_rast <- terra::rast(nc_file, subds = "swbi_3")
dates_vec <- terra::time(ref_rast)

if (is.null(dates_vec) || all(is.na(dates_vec))) {
  dates_vec <- seq.Date(as.Date("1950-01-01"), by = "month", length.out = terra::nlyr(ref_rast))
} else {
  dates_vec <- as.Date(dates_vec)
}
dates_num <- as.numeric(dates_vec)

r_ext <- terra::ext(ref_rast)
crop_ext <- terra::ext(
  max(terra::xmin(r_ext), -80),
  min(terra::xmax(r_ext), -55),
  max(terra::ymin(r_ext), 45),
  min(terra::ymax(r_ext), 63)
)

domain_cell_rast <- terra::crop(ref_rast[[1]], crop_ext)

# Lightweight 0.1° grid lines (instant browser rendering, zero polygon lag)
lon_edges <- seq(terra::xmin(crop_ext), terra::xmax(crop_ext), by = terra::xres(domain_cell_rast))
lat_edges <- seq(terra::ymin(crop_ext), terra::ymax(crop_ext), by = terra::yres(domain_cell_rast))
grid_lines_list <- c(
  lapply(lon_edges, function(x) cbind(c(x, x), c(terra::ymin(crop_ext), terra::ymax(crop_ext)))),
  lapply(lat_edges, function(y) cbind(c(terra::xmin(crop_ext), terra::xmax(crop_ext)), c(y, y)))
)
grid_lines_vect <- terra::vect(grid_lines_list, type = "lines", crs = "EPSG:4326")

# Keep persistent NetCDF connections open for ultra-fast 1D time-series reads
nc_idx_conn   <- ncdf4::nc_open(nc_file)
nc_meteo_conn <- ncdf4::nc_open(meteo_file)
onStop(function() {
  try(ncdf4::nc_close(nc_idx_conn), silent = TRUE)
  try(ncdf4::nc_close(nc_meteo_conn), silent = TRUE)
})

nc_idx_lons <- ncdf4::ncvar_get(nc_idx_conn, "longitude")
nc_idx_lats <- ncdf4::ncvar_get(nc_idx_conn, "latitude")
nc_met_lons <- ncdf4::ncvar_get(nc_meteo_conn, "longitude")
nc_met_lats <- ncdf4::ncvar_get(nc_meteo_conn, "latitude")

extract_nc_1d <- function(nc_conn, var_name, lons_vec, lats_vec, lon, lat) {
  ix <- which.min(abs(lons_vec - lon))
  iy <- which.min(abs(lats_vec - lat))
  as.numeric(ncdf4::ncvar_get(nc_conn, var_name, start = c(ix, iy, 1), count = c(1, 1, -1)))
}

# Load Kuiper V* goodness-of-fit masks directly from drought_dist_params_1970_2020.nc
kuiper_valid_cache <- new.env(parent = emptyenv())
if (file.exists(params_file)) {
  nc_p <- ncdf4::nc_open(params_file)
  invisible(capture.output({
    cal_start_att <- ncdf4::ncatt_get(nc_p, 0, "calibration_start")$value
    cal_end_att   <- ncdf4::ncatt_get(nc_p, 0, "calibration_end")$value
  }))
  n_years_cal <- if (!is.null(cal_start_att) && !is.null(cal_end_att)) {
    as.numeric(cal_end_att) - as.numeric(cal_start_att) + 1
  } else {
    51
  }
  
  kv_raw   <- ncdf4::ncvar_get(nc_p, "kuiper_v")
  idx_vals <- tolower(ncdf4::ncvar_get(nc_p, "index"))
  sc_vals  <- as.integer(ncdf4::ncvar_get(nc_p, "scale"))
  ncdf4::nc_close(nc_p)
  
  for (i_idx in seq_along(idx_vals)) {
    for (s_idx in seq_along(sc_vals)) {
      sc <- sc_vals[s_idx]
      month_layers <- lapply(1:12, function(m) {
        n_eff <- if (m < sc) n_years_cal - 1 else n_years_cal
        scale_factor <- sqrt(n_eff) + 0.155 + 0.24 / sqrt(n_eff)
        v_mat <- t(kv_raw[, , m, s_idx, i_idx])
        v_star_mat <- v_mat * scale_factor
        r_m <- terra::rast(ref_rast[[1]])
        terra::values(r_m) <- as.vector(t(v_star_mat <= 1.747))
        terra::crop(r_m, crop_ext)
      })
      r_12m <- terra::rast(month_layers)
      names(r_12m) <- paste0("m", 1:12)
      assign(paste0(idx_vals[i_idx], "_", sc), r_12m, envir = kuiper_valid_cache)
    }
  }
}

get_valid_mask_12m <- function(subds_name) {
  if (exists(subds_name, envir = kuiper_valid_cache)) {
    get(subds_name, envir = kuiper_valid_cache)
  } else {
    NULL
  }
}

rast_cache <- new.env(parent = emptyenv())
get_index_rast <- function(subds_name) {
  if (!exists(subds_name, envir = rast_cache)) {
    assign(subds_name, terra::rast(nc_file, subds = subds_name), envir = rast_cache)
  }
  get(subds_name, envir = rast_cache)
}

meteo_cache <- new.env(parent = emptyenv())
get_meteo_rast <- function(var_name) {
  if (!exists(var_name, envir = meteo_cache)) {
    assign(var_name, terra::rast(meteo_file, subds = var_name), envir = meteo_cache)
  }
  get(var_name, envir = meteo_cache)
}

# 1. Okabe-Ito colorblind-safe palette + mixed line types
idx_pub_colors <- c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#F0E442", "#000000")
idx_pub_ltys   <- c(1, 1, 2, 1, 4, 2, 1, 3)

get_idx_pub_style <- function(n) {
  idx <- ((seq_len(max(n, 1)) - 1) %% length(idx_pub_colors)) + 1
  list(colors = idx_pub_colors[idx], ltys = idx_pub_ltys[idx])
}

# 2. Publication palette + mixed line types for Climate Variables
meteo_pub_colors <- c("#a61c1c", "#3b7ea1", "#115e1a", "#d95f02", "#6a3d9a", "#008080", "#8c510a", "#333333")
meteo_pub_ltys   <- c(1, 1, 2, 1, 4, 2, 1, 3)

get_meteo_pub_style <- function(n) {
  idx <- ((seq_len(max(n, 1)) - 1) %% length(meteo_pub_colors)) + 1
  list(colors = meteo_pub_colors[idx], ltys = meteo_pub_ltys[idx])
}

drought_base_pal <- colorNumeric(
  palette = c("#8c510a", "#bf812d", "#dfc27d", "#f6e8c3", "#f5f5f5", "#c7eae5", "#80cdc1", "#35978f", "#01665e"),
  domain = c(-3, 3),
  na.color = "transparent"
)

drought_map_pal_with_gray <- function(x) {
  cols <- rep("transparent", length(x))
  is_masked <- !is.na(x) & (x < -100)
  is_valid  <- !is.na(x) & !is_masked
  cols[is_masked] <- "#9ca3af"
  if (any(is_valid)) {
    v_clamped <- pmin(pmax(x[is_valid], -3), 3)
    cols[is_valid] <- drought_base_pal(v_clamped)
  }
  cols
}

get_meteo_map_style <- function(var_code, r_vals) {
  valid_v <- r_vals[is.finite(r_vals)]
  if (length(valid_v) > 0) {
    qs <- as.numeric(stats::quantile(valid_v, probs = c(0.02, 0.98), na.rm = TRUE))
    if (qs[1] == qs[2]) qs <- range(valid_v, na.rm = TRUE)
    if (qs[1] == qs[2]) qs <- qs + c(-0.5, 0.5)
    pad <- 0.02 * (qs[2] - qs[1])
    dom <- c(qs[1] - pad, qs[2] + pad)
  } else {
    dom <- c(0, 1)
  }
  
  if (var_code %in% c("t2m", "t2m_min", "t2m_max", "d2m")) {
    # Anchor 0°C strictly to white (#f7f7f7):
    # - Negative values map strictly to blues (#2166ac -> #d1e5f0)
    # - Positive values map strictly to reds (#fddbc7 -> #b2182b)
    # - If 0°C is outside the month's range, white is never used
    cold_ramp <- grDevices::colorRamp(c("#2166ac", "#4393c3", "#92c5de", "#d1e5f0", "#f7f7f7"), space = "Lab")
    warm_ramp <- grDevices::colorRamp(c("#f7f7f7", "#fddbc7", "#f4a582", "#d6604d", "#b2182b"), space = "Lab")
    
    t_min <- dom[1]
    t_max <- dom[2]
    
    pal <- function(x) {
      cols <- rep("transparent", length(x))
      ok <- is.finite(x)
      if (!any(ok)) return(cols)
      
      xv <- pmin(pmax(x[ok], t_min), t_max)
      neg <- xv < 0
      pos <- xv > 0
      zer <- xv == 0
      
      if (any(neg)) {
        denom_neg <- max(abs(t_min), 1e-6)
        u_neg <- pmin(pmax(1 - abs(xv[neg]) / denom_neg, 0), 1)
        rgb_neg <- cold_ramp(u_neg)
        cols[ok][neg] <- grDevices::rgb(rgb_neg[, 1], rgb_neg[, 2], rgb_neg[, 3], maxColorValue = 255)
      }
      if (any(pos)) {
        denom_pos <- max(t_max, 1e-6)
        u_pos <- pmin(pmax(xv[pos] / denom_pos, 0), 1)
        rgb_pos <- warm_ramp(u_pos)
        cols[ok][pos] <- grDevices::rgb(rgb_pos[, 1], rgb_pos[, 2], rgb_pos[, 3], maxColorValue = 255)
      }
      if (any(zer)) {
        cols[ok][zer] <- "#f7f7f7"
      }
      cols
    }
    attr(pal, "colorType") <- "numeric"
    attr(pal, "colorArgs") <- list(na.color = "transparent")
  } else if (var_code %in% c("tp", "sf", "pet_pt", "snowmelt", "snow_runoff")) {
    dom[1] <- max(0, dom[1])
    pal <- colorNumeric(
      palette = c("#f7fbff", "#deebf7", "#c6dbef", "#9ecae1", "#6baed6", "#4292c6", "#2171b5", "#084594"),
      domain = dom,
      na.color = "transparent"
    )
  } else if (var_code == "swe") {
    dom[1] <- max(0, dom[1])
    pal <- colorNumeric(
      palette = c("#f7fcfd", "#e0ecf4", "#bfd3e6", "#9ebcda", "#8c96c6", "#8c6bb1", "#88419d", "#4d004b"),
      domain = dom,
      na.color = "transparent"
    )
  } else if (var_code == "ssrd") {
    dom[1] <- max(0, dom[1])
    pal <- colorNumeric(
      palette = c("#ffffcc", "#ffeda0", "#fed976", "#feb24c", "#fd8d3c", "#fc4e2a", "#e31a1c", "#800026"),
      domain = dom,
      na.color = "transparent"
    )
  } else if (var_code == "fal") {
    dom <- c(max(0, dom[1]), min(1, dom[2]))
    pal <- colorNumeric(
      palette = c("#1b4332", "#40916c", "#95d5b2", "#d8f3dc", "#f8f9fa", "#ffffff"),
      domain = dom,
      na.color = "transparent"
    )
  } else {
    pal <- colorNumeric(palette = "viridis", domain = dom, na.color = "transparent")
  }
  list(pal = pal, domain = dom)
}




# --- 2. WARM DARK UI THEME & SCROLLABLE FULL-VIEWPORT CARDS ---
app_theme <- bs_theme(
  version = 5,
  bg = "#171411",
  fg = "#f3ede6",
  primary = "#e07a38",
  secondary = "#2c251f",
  success = "#c98a3c",
  base_font = font_google("Inter"),
  "border-color" = "#362e26",
  "card-bg" = "#211c18",
  "sidebar-bg" = "#1d1915",
  "input-bg" = "#15120f",
  "input-border-color" = "#42382e"
)

ui <- page_sidebar(
  theme = app_theme,
  fillable = FALSE,
  title = tags$div(
    style = "display: flex; align-items: baseline; gap: 10px;",
    tags$span("Quebec Hydro-Climatic Drought Indices", style = "font-weight: 600; letter-spacing: -0.01em;"),
    tags$span("1950–2026", style = "font-size: 0.85rem; color: #b8aca0; font-weight: 500;")
  ),
  
  tags$head(
    tags$style(HTML("
      .card { border-radius: 10px; box-shadow: 0 4px 16px rgba(0,0,0,0.4); margin-bottom: 24px; }
      .card-header { background-color: #211c18; font-weight: 600; font-size: 0.94rem; color: #f3ede6; padding: 12px 18px; border-bottom: 1px solid #362e26; }
      .step-title { font-size: 0.75rem; font-weight: 700; text-transform: uppercase; letter-spacing: 0.05em; color: #f4a261; margin-bottom: 8px; }
      #pinned_summary { background-color: #15120f; color: #e2d9ce; border: 1px solid #362e26; border-radius: 6px; font-size: 0.8rem; padding: 8px 10px; margin-top: 8px; }
      .shiny-options-group { font-size: 0.83rem; }
      .map-controls .form-group, .map-controls .checkbox, .ts-slider-box .form-group { margin-bottom: 0 !important; }
      .step-btn {
        background-color: #2c251f !important;
        color: #ffffff !important;
        border: 1px solid #8c7b6b !important;
        padding: 3px 10px !important;
        font-size: 0.85rem !important;
        font-weight: 700 !important;
        line-height: 1.2 !important;
      }
      .step-btn:hover {
        background-color: #e07a38 !important;
        border-color: #e07a38 !important;
        color: #ffffff !important;
      }
      .ts-slider-box { min-height: 36px; padding: 4px 16px 4px 16px; background-color: #181411; border-top: 1px solid #362e26; }
      .ts-slider-box .irs--shiny { height: 28px !important; }
      .ts-slider-box .irs--shiny .irs-line, .ts-slider-box .irs--shiny .irs-bar { top: 16px !important; height: 4px !important; }
      .ts-slider-box .irs--shiny .irs-handle { top: 11px !important; width: 14px !important; height: 14px !important; }
      .ts-slider-box .irs--shiny .irs-from, .ts-slider-box .irs--shiny .irs-to, .ts-slider-box .irs--shiny .irs-single { font-size: 0.72rem !important; padding: 1px 5px !important; top: 0px !important; }
      .ts-slider-box .irs--shiny .irs-min, .ts-slider-box .irs--shiny .irs-max { display: none !important; }
    "))
  ),
  
  sidebar = sidebar(
    width = 340,
    div(class = "step-title", "1. Location (0.1° Grid)"),
    p("Click anywhere on the map or enter coordinates:", style = "font-size: 0.84rem; color: #b8aca0; margin-bottom: 10px;"),
    layout_columns(
      col_widths = c(6, 6),
      numericInput("lat", "Latitude (°N)", value = 45.45, min = 45, max = 63, step = 0.1),
      numericInput("lon", "Longitude (°W)", value = -75.75, min = -80, max = -55, step = 0.1)
    ),
    textInput("point_name", "Location Name (optional)", value = "", placeholder = "e.g., Gatineau"),
    layout_columns(
      col_widths = c(6, 6),
      actionButton("add_pt", "Pin to Graph", class = "btn-primary btn-sm", style = "width: 100%; font-weight: 500;"),
      actionButton("clear_pts", "Clear Pinned", class = "btn-outline-secondary btn-sm", style = "width: 100%;")
    ),
    verbatimTextOutput("pinned_summary", placeholder = TRUE),
    
    hr(style = "border-color: #362e26; margin: 14px 0;"),
    div(class = "step-title", "2. Indices & Timescales"),
    checkboxGroupInput(
      "indices",
      "Climate Indices",
      choices = index_choices,
      selected = c("swbi")
    ),
    checkboxGroupInput(
      "scales",
      "Accumulation Timescales",
      choices = scale_choices,
      selected = c("3"),
      inline = TRUE
    ),
    checkboxInput(
      "mask_low_conf",
      "Mask Low-Confidence Winter Cells (V* > 1.747)",
      value = TRUE
    ),
    
    hr(style = "border-color: #362e26; margin: 14px 0;"),
    div(class = "step-title", "3. Climate Variables & Export"),
    downloadButton("download_csv", "Download Indices (.csv)", class = "btn-primary", style = "width: 100%; font-weight: 500;"),
    
    div(style = "margin-top: 14px;"),
    checkboxGroupInput(
      "meteo_vars",
      "Climate Variables (Plot & Separate CSV)",
      choices = meteo_choices,
      selected = character(0)
    ),
    checkboxInput(
      "plot_meteo",
      "Plot Checked Climate Variables",
      value = TRUE
    ),
    uiOutput("meteo_download_ui")
  ),
  
  # CARD 1: FULL-SCREEN MAP
  card(
    card_header(
      tags$div(
        class = "map-controls",
        style = "display: flex; justify-content: space-between; align-items: center; gap: 12px; flex-wrap: wrap;",
        tags$span("Spatial Map — 0.1° Grid (Scroll down for Time Series)"),
        tags$div(
          style = "display: flex; align-items: center; gap: 10px; flex-wrap: wrap;",
          checkboxInput("show_map_colors", "Show Colored Map", value = TRUE),
          div(
            style = "width: 185px;",
            selectInput("map_layer", NULL, choices = map_layer_choices, selected = "idx:swbi_3", width = "100%")
          ),
          actionButton("prev_month", "◀", class = "step-btn", title = "Previous month"),
          div(
            style = "width: 215px;",
            sliderInput(
              "map_date", NULL,
              min = min(dates_vec),
              max = max(dates_vec),
              value = max(dates_vec),
              timeFormat = "%Y-%m",
              step = 30,
              ticks = FALSE,
              width = "100%"
            )
          ),
          actionButton("next_month", "▶", class = "step-btn", title = "Next month")
        )
      )
    ),
    card_body(
      padding = 0,
      leafletOutput("map", height = "74vh")
    )
  ),
  
  # CARD 2: GENEROUS TIME SERIES VIEWPORT
  card(
    card_header(
      tags$div(
        style = "display: flex; justify-content: space-between; align-items: center; gap: 24px; flex-wrap: wrap;",
        tags$span("Time Series Analysis"),
        tags$span("Drag slider or plot to zoom • Double-click to reset",
                  style = "font-size: 0.8rem; font-weight: 400; color: #b8aca0;")
      )
    ),
    card_body(
      padding = 10,
      plotOutput(
        "ts_plot",
        height = "640px",
        brush = brushOpts(id = "ts_brush", direction = "x", resetOnNew = TRUE),
        dblclick = "ts_dblclick"
      ),
      tags$div(
        class = "ts-slider-box",
        sliderInput(
          "ts_date_range",
          label = NULL,
          min = min(dates_vec),
          max = max(dates_vec),
          value = c(min(dates_vec), max(dates_vec)),
          timeFormat = "%Y-%m",
          step = 30,
          ticks = FALSE,
          width = "100%"
        )
      )
    )
  )
)

# --- 3. SERVER LOGIC ---
server <- function(input, output, session) {
  
  from_map_click <- reactiveVal(FALSE)
  ts_range_debounced <- debounce(reactive(input$ts_date_range), 120)
  map_date_debounced <- debounce(reactive(input$map_date), 120)
  
  pinned_pts <- reactiveVal(
    data.frame(
      lat = numeric(0),
      lon = numeric(0),
      name = character(0),
      label = character(0),
      stringsAsFactors = FALSE
    )
  )
  
  fmt_coord_label <- function(lat, lon) {
    paste0("(", lat, "°N, ", abs(lon), "°W)")
  }
  
  resolve_point_name <- function(lat, lon, custom_name) {
    trimmed <- trimws(custom_name)
    if (nzchar(trimmed)) {
      trimmed
    } else {
      paste0(lat, "N_", abs(lon), "W")
    }
  }
  
  output$meteo_download_ui <- renderUI({
    if (length(input$meteo_vars) > 0) {
      downloadButton(
        "download_meteo_csv",
        "Download Climate Variables (.csv)",
        class = "btn-success",
        style = "width: 100%; font-weight: 500; margin-top: 6px;"
      )
    }
  })
  
  observeEvent(input$prev_month, {
    req(input$map_date)
    cur_idx <- which.min(abs(dates_num - as.numeric(as.Date(input$map_date))))
    new_idx <- max(1, cur_idx - 1)
    updateSliderInput(session, "map_date", value = dates_vec[new_idx])
  })
  
  observeEvent(input$next_month, {
    req(input$map_date)
    cur_idx <- which.min(abs(dates_num - as.numeric(as.Date(input$map_date))))
    new_idx <- min(length(dates_vec), cur_idx + 1)
    updateSliderInput(session, "map_date", value = dates_vec[new_idx])
  })
  
  observeEvent(input$add_pt, {
    req(input$lat, input$lon)
    cur <- pinned_pts()
    pt_name <- resolve_point_name(input$lat, input$lon, input$point_name)
    pt_label <- paste0(pt_name, " ", fmt_coord_label(input$lat, input$lon))
    
    match_idx <- which(abs(cur$lat - input$lat) < 1e-6 & abs(cur$lon - input$lon) < 1e-6)
    if (length(match_idx) > 0) {
      cur$name[match_idx[1]] <- pt_name
      cur$label[match_idx[1]] <- pt_label
      pinned_pts(cur)
    } else {
      new_row <- data.frame(
        lat = input$lat,
        lon = input$lon,
        name = pt_name,
        label = pt_label,
        stringsAsFactors = FALSE
      )
      pinned_pts(rbind(cur, new_row))
    }
    
    updateTextInput(session, "point_name", value = "")
  })
  
  observeEvent(input$clear_pts, {
    pinned_pts(
      data.frame(
        lat = numeric(0),
        lon = numeric(0),
        name = character(0),
        label = character(0),
        stringsAsFactors = FALSE
      )
    )
  })
  
  output$pinned_summary <- renderText({
    pts <- pinned_pts()
    if (nrow(pts) == 0) {
      "Pinned points: none (showing active point)"
    } else {
      paste0("Pinned points (", nrow(pts), "):\n", paste0("• ", pts$label, collapse = "\n"))
    }
  })
  
  highlight_cell_at <- function(proxy, lon, lat) {
    proxy %>% clearGroup("highlight_layer")
    cell <- terra::cellFromXY(domain_cell_rast, cbind(lon, lat))
    if (length(cell) == 0 || is.na(cell[1])) return()
    xy <- terra::xyFromCell(domain_cell_rast, cell[1])
    dx <- terra::xres(domain_cell_rast) / 2
    dy <- terra::yres(domain_cell_rast) / 2
    proxy %>%
      addRectangles(
        lng1 = xy[1] - dx, lat1 = xy[2] - dy,
        lng2 = xy[1] + dx, lat2 = xy[2] + dy,
        layerId = "highlighted_cell",
        group = "highlight_layer",
        color = "#d55e00",
        weight = 2.5,
        opacity = 1,
        fillColor = "#e9c46a",
        fillOpacity = 0.25,
        options = pathOptions(interactive = FALSE)
      )
  }
  
  output$map <- renderLeaflet({
    init_lat <- isolate(input$lat)
    init_lon <- isolate(input$lon)
    
    m <- leaflet() %>%
      addTiles() %>%
      setView(lng = -72.5, lat = 52.0, zoom = 5) %>%
      addPolylines(
        data = grid_lines_vect,
        group = "grid_lines",
        color = "#374151",
        weight = 0.35,
        opacity = 0.25,
        options = pathOptions(interactive = FALSE)
      ) %>%
      addMarkers(lng = init_lon, lat = init_lat, layerId = "selected_pt", group = "marker_layer")
    
    highlight_cell_at(m, init_lon, init_lat)
  })
  
  
  observe({
    proxy <- leafletProxy("map")
    
    if (!isTRUE(input$show_map_colors)) {
      proxy %>%
        clearImages() %>%
        clearControls()
      return()
    }
    
    m_date <- map_date_debounced()
    req(input$map_layer, m_date)
    parts <- strsplit(input$map_layer, ":", fixed = TRUE)[[1]]
    layer_type <- parts[1]
    layer_code <- parts[2]
    
    if (layer_type == "idx") {
      r_sub <- tryCatch(get_index_rast(layer_code), error = function(e) NULL)
      req(!is.null(r_sub))
      
      nearest_idx <- which.min(abs(dates_num - as.numeric(as.Date(m_date))))
      r_slice <- terra::crop(r_sub[[nearest_idx]], crop_ext)
      r_display <- terra::clamp(r_slice, lower = -3, upper = 3, values = TRUE)
      
      has_gray_cells <- FALSE
      if (isTRUE(input$mask_low_conf)) {
        r_mask_12m <- get_valid_mask_12m(layer_code)
        if (!is.null(r_mask_12m)) {
          cal_m <- as.integer(format(dates_vec[nearest_idx], "%m"))
          r_m_valid <- r_mask_12m[[cal_m]]
          vals_disp <- terra::values(r_display)
          vals_ok   <- terra::values(r_m_valid)
          bad_land  <- !is.na(vals_disp) & (is.na(vals_ok) | vals_ok == 0)
          if (any(bad_land)) {
            vals_disp[bad_land] <- -999
            terra::values(r_display) <- vals_disp
            has_gray_cells <- TRUE
          }
        }
      }
      
      proxy %>%
        clearImages() %>%
        clearControls() %>%
        addRasterImage(
          r_display,
          colors = drought_map_pal_with_gray,
          opacity = 0.88,
          project = TRUE,
          method = "ngb"
        ) %>%
        addLegend(
          position = "bottomright",
          pal = drought_base_pal,
          values = c(-3, 3),
          title = paste0(toupper(sub("_", "-", layer_code)), " (", format(dates_vec[nearest_idx], "%Y-%m"), ")"),
          opacity = 0.95
        )
      
      if (has_gray_cells) {
        proxy %>%
          addLegend(
            position = "bottomright",
            colors = "#9ca3af",
            labels = "Masked (V* > 1.747)",
            opacity = 0.95
          )
      }
    } else {
      r_sub <- tryCatch(get_meteo_rast(layer_code), error = function(e) NULL)
      req(!is.null(r_sub))
      
      m_dates <- terra::time(r_sub)
      if (is.null(m_dates) || all(is.na(m_dates))) {
        m_dates <- dates_vec[seq_len(terra::nlyr(r_sub))]
      } else {
        m_dates <- as.Date(m_dates)
      }
      nearest_idx <- which.min(abs(as.numeric(m_dates) - as.numeric(as.Date(m_date))))
      r_slice <- terra::crop(r_sub[[nearest_idx]], crop_ext)
      
      style_obj <- get_meteo_map_style(layer_code, terra::values(r_slice))
      r_clamped <- terra::clamp(r_slice, lower = style_obj$domain[1], upper = style_obj$domain[2], values = TRUE)
      short_lbl <- if (layer_code %in% names(meteo_short_labels)) meteo_short_labels[[layer_code]] else layer_code
      
      proxy %>%
        clearImages() %>%
        clearControls() %>%
        addRasterImage(
          r_clamped,
          colors = style_obj$pal,
          opacity = 0.88,
          project = TRUE,
          method = "ngb"
        ) %>%
        addLegend(
          position = "bottomright",
          pal = style_obj$pal,
          values = style_obj$domain,
          title = paste0(short_lbl, " (", format(m_dates[nearest_idx], "%Y-%m"), ")"),
          opacity = 0.95
        )
    }
  })
  
  observeEvent(input$map_click, {
    click <- input$map_click
    req(click$lng, click$lat)
    
    cell <- terra::cellFromXY(domain_cell_rast, cbind(click$lng, click$lat))
    if (length(cell) == 0 || is.na(cell[1])) return()
    
    xy <- terra::xyFromCell(domain_cell_rast, cell[1])
    new_lon <- round(xy[1], 4)
    new_lat <- round(xy[2], 4)
    
    proxy <- leafletProxy("map")
    highlight_cell_at(proxy, new_lon, new_lat)
    proxy %>% addMarkers(lng = new_lon, lat = new_lat, layerId = "selected_pt", group = "marker_layer")
    
    from_map_click(TRUE)
    updateNumericInput(session, "lat", value = new_lat)
    updateNumericInput(session, "lon", value = new_lon)
  })
  
  observeEvent(list(input$lat, input$lon), {
    req(input$lat, input$lon)
    
    if (isTRUE(from_map_click())) {
      from_map_click(FALSE)
      return()
    }
    
    proxy <- leafletProxy("map") %>%
      addMarkers(lng = input$lon, lat = input$lat, layerId = "selected_pt", group = "marker_layer")
    highlight_cell_at(proxy, input$lon, input$lat)
  }, ignoreInit = TRUE)
  
  observeEvent(input$ts_brush, {
    b <- input$ts_brush
    req(b$xmin, b$xmax)
    d_start <- as.Date(b$xmin, origin = "1970-01-01")
    d_end   <- as.Date(b$xmax, origin = "1970-01-01")
    updateSliderInput(session, "ts_date_range", value = c(max(min(dates_vec), d_start), min(max(dates_vec), d_end)))
  })
  
  observeEvent(input$ts_dblclick, {
    updateSliderInput(session, "ts_date_range", value = c(min(dates_vec), max(dates_vec)))
  })
  
  active_locations <- reactive({
    req(input$lat, input$lon)
    pinned <- pinned_pts()
    cur_name <- resolve_point_name(input$lat, input$lon, input$point_name)
    cur_row <- data.frame(
      lat = input$lat,
      lon = input$lon,
      name = cur_name,
      label = paste0(cur_name, " ", fmt_coord_label(input$lat, input$lon), " [active]"),
      stringsAsFactors = FALSE
    )
    
    locs <- if (nrow(pinned) == 0) {
      cur_row
    } else {
      already_pinned <- abs(pinned$lat - input$lat) < 1e-6 & abs(pinned$lon - input$lon) < 1e-6
      if (any(already_pinned)) {
        pinned$label[already_pinned] <- paste0(pinned$label[already_pinned], " [active]")
        pinned
      } else {
        rbind(pinned, cur_row)
      }
    }
    
    locs$color <- get_idx_pub_style(nrow(locs))$colors
    locs
  })
  
  observe({
    locs <- active_locations()
    proxy <- leafletProxy("map") %>% clearGroup("pinned_markers")
    
    if (nrow(locs) > 0) {
      proxy %>%
        addCircleMarkers(
          lng = locs$lon,
          lat = locs$lat,
          group = "pinned_markers",
          radius = 7,
          color = "#111111",
          weight = 2,
          opacity = 1,
          fillColor = locs$color,
          fillOpacity = 0.95,
          label = locs$label,
          popup = paste0("<strong>", locs$label, "</strong>"),
          options = pathOptions(interactive = TRUE)
        )
    }
  })
  
  # 1. Drought Indices: ultra-fast 1D ncdf4 extraction + Okabe-Ito palette
  extracted_series <- reactive({
    if (length(input$indices) == 0 || length(input$scales) == 0) return(list())
    
    locs <- active_locations()
    pts_vect <- terra::vect(cbind(locs$lon, locs$lat), crs = "EPSG:4326")
    cal_months_ts <- as.integer(format(dates_vec, "%m"))
    
    series_out <- list()
    for (idx_code in input$indices) {
      for (sc in input$scales) {
        subds_name <- paste0(idx_code, "_", sc)
        
        valid_mat <- NULL
        if (isTRUE(input$mask_low_conf)) {
          r_mask_12m <- get_valid_mask_12m(subds_name)
          if (!is.null(r_mask_12m)) {
            valid_mat <- terra::extract(r_mask_12m, pts_vect)[, -1, drop = FALSE]
          }
        }
        
        for (i in seq_len(nrow(locs))) {
          vals <- round(extract_nc_1d(nc_idx_conn, subds_name, nc_idx_lons, nc_idx_lats, locs$lon[i], locs$lat[i]), 4)
          if (!is.null(valid_mat)) {
            m_flags <- as.logical(valid_mat[i, cal_months_ts])
            vals[is.na(m_flags) | !m_flags] <- NA_real_
          }
          
          display_tag <- paste0(toupper(idx_code), "-", sc)
          series_out[[length(series_out) + 1]] <- list(
            col_key = subds_name,
            display_tag = display_tag,
            lat = locs$lat[i],
            lon = locs$lon[i],
            name = locs$name[i],
            label = paste0(display_tag, " — ", locs$name[i]),
            values = vals
          )
        }
      }
    }
    
    st <- get_idx_pub_style(length(series_out))
    for (k in seq_along(series_out)) {
      series_out[[k]]$color <- st$colors[k]
      series_out[[k]]$lty   <- st$ltys[k]
    }
    series_out
  })
  
  # 2. Climate Variables: ultra-fast 1D ncdf4 extraction + publication palette
  extracted_meteo_series <- reactive({
    if (!isTRUE(input$plot_meteo) || length(input$meteo_vars) == 0) return(list())
    
    locs <- active_locations()
    meteo_out <- list()
    
    for (m_var in input$meteo_vars) {
      short_lbl <- if (m_var %in% names(meteo_short_labels)) meteo_short_labels[[m_var]] else m_var
      for (i in seq_len(nrow(locs))) {
        vals <- round(extract_nc_1d(nc_meteo_conn, m_var, nc_met_lons, nc_met_lats, locs$lon[i], locs$lat[i]), 4)
        meteo_out[[length(meteo_out) + 1]] <- list(
          var_code = m_var,
          short_label = short_lbl,
          dates = dates_vec[seq_along(vals)],
          label = paste0(short_lbl, " — ", locs$name[i]),
          values = vals
        )
      }
    }
    
    st <- get_meteo_pub_style(length(meteo_out))
    for (k in seq_along(meteo_out)) {
      meteo_out[[k]]$color <- st$colors[k]
      meteo_out[[k]]$lty   <- st$ltys[k]
    }
    meteo_out
  })
  
  output$ts_plot <- renderPlot({
    idx_list   <- extracted_series()
    meteo_list <- extracted_meteo_series()
    
    has_idx   <- length(idx_list) > 0 && any(vapply(idx_list, function(s) !all(is.na(s$values)), logical(1)))
    has_meteo <- length(meteo_list) > 0 && any(vapply(meteo_list, function(s) !all(is.na(s$values)), logical(1)))
    
    validate(need(has_idx || has_meteo, "Select at least one climate index or climate variable to plot (or move off masked/ocean cells)."))
    
    zr <- ts_range_debounced()
    xlim_arg <- if (!is.null(zr)) as.Date(zr) else range(dates_vec, na.rm = TRUE)
    
    n_panels <- as.integer(has_idx) + as.integer(has_meteo)
    op <- par(
      mfrow = c(n_panels, 1),
      bg = "#ffffff",
      fg = "#111111",
      col.axis = "#111111",
      col.lab = "#111111",
      col.main = "#111111",
      cex.axis = 1.05,
      cex.lab = 1.1,
      cex.main = 1.12,
      mar = c(3.8, 4.6, 2.4, 12.2)
    )
    on.exit(par(op), add = TRUE)
    
    if (has_idx) {
      all_y <- unlist(lapply(idx_list, function(s) s$values))
      ylim_arg <- range(all_y, na.rm = TRUE)
      cols <- vapply(idx_list, function(s) s$color, character(1))
      ltys <- vapply(idx_list, function(s) s$lty, numeric(1))
      combos <- unique(vapply(idx_list, function(s) s$display_tag, character(1)))
      
      plot(
        dates_vec, idx_list[[1]]$values,
        type = "l", col = cols[1], lty = ltys[1], lwd = 2.1,
        xlim = xlim_arg, ylim = ylim_arg,
        xlab = if (n_panels == 1) "Year" else "",
        ylab = "Standardized Index (Z)",
        main = paste0(paste(combos, collapse = ", "), " Comparison"),
        frame.plot = TRUE
      )
      abline(
        h = c(-2, -1, 0, 1, 2),
        col = c("#d9534f", "#f0ad4e", "#999999", "#5bc0de", "#337ab7"),
        lty = 3,
        lwd = 0.9
      )
      
      if (length(idx_list) > 1) {
        for (i in 2:length(idx_list)) {
          lines(dates_vec, idx_list[[i]]$values, col = cols[i], lty = ltys[i], lwd = 2.1)
        }
      }
      
      par(xpd = TRUE)
      usr <- par("usr")
      x_span <- usr[2] - usr[1]
      legend(
        x = usr[2] + 0.015 * x_span,
        y = usr[4],
        legend = vapply(idx_list, function(s) s$label, character(1)),
        col = cols,
        lty = ltys,
        lwd = 2.2,
        y.intersp = 1.15,
        bty = "n",
        text.col = "#111111",
        cex = 0.88
      )
      par(xpd = FALSE)
    }
    
    if (has_meteo) {
      all_my <- unlist(lapply(meteo_list, function(s) s$values))
      ylim_m <- range(all_my, na.rm = TRUE)
      m_cols <- vapply(meteo_list, function(s) s$color, character(1))
      m_ltys <- vapply(meteo_list, function(s) s$lty, numeric(1))
      m_tags <- unique(vapply(meteo_list, function(s) s$short_label, character(1)))
      
      plot(
        meteo_list[[1]]$dates, meteo_list[[1]]$values,
        type = "l", col = m_cols[1], lty = m_ltys[1], lwd = 2.1,
        xlim = xlim_arg, ylim = ylim_m,
        xlab = "Year",
        ylab = if (length(m_tags) == 1) m_tags[1] else "Climate Variable Value",
        main = paste0("Climate Variables: ", paste(m_tags, collapse = ", ")),
        frame.plot = TRUE
      )
      
      if (length(meteo_list) > 1) {
        for (i in 2:length(meteo_list)) {
          lines(meteo_list[[i]]$dates, meteo_list[[i]]$values, col = m_cols[i], lty = m_ltys[i], lwd = 2.1)
        }
      }
      
      par(xpd = TRUE)
      usr_m <- par("usr")
      x_span_m <- usr_m[2] - usr_m[1]
      legend(
        x = usr_m[2] + 0.015 * x_span_m,
        y = usr_m[4],
        legend = vapply(meteo_list, function(s) s$label, character(1)),
        col = m_cols,
        lty = m_ltys,
        lwd = 2.2,
        y.intersp = 1.15,
        bty = "n",
        text.col = "#111111",
        cex = 0.88
      )
      par(xpd = FALSE)
    }
  }, bg = "#ffffff")
  
  output$download_csv <- downloadHandler(
    filename = function() {
      locs <- active_locations()
      idx_tag <- paste(input$indices, collapse = "_")
      sc_tag  <- paste0("sc", paste(input$scales, collapse = "_"))
      if (nrow(locs) == 1) {
        paste0(idx_tag, "_", sc_tag, "_", make.names(locs$name[1]), ".csv")
      } else {
        paste0(idx_tag, "_", sc_tag, "_wide_", nrow(locs), "_pts.csv")
      }
    },
    content = function(file) {
      validate(need(length(input$indices) > 0 && length(input$scales) > 0, "Select at least one index and scale."))
      series_list <- extracted_series()
      raw_cols <- paste0(
        vapply(series_list, function(s) s$col_key, character(1)),
        "_",
        vapply(series_list, function(s) s$name, character(1))
      )
      col_names <- make.unique(make.names(raw_cols))
      
      wide_df <- data.frame(date = dates_vec, stringsAsFactors = FALSE)
      for (i in seq_along(series_list)) {
        wide_df[[col_names[i]]] <- series_list[[i]]$values
      }
      write.csv(wide_df, file, row.names = FALSE)
    }
  )
  
  output$download_meteo_csv <- downloadHandler(
    filename = function() {
      locs <- active_locations()
      if (nrow(locs) == 1) {
        paste0("meteo_", make.names(locs$name[1]), ".csv")
      } else {
        paste0("meteo_wide_", nrow(locs), "_pts.csv")
      }
    },
    content = function(file) {
      req(length(input$meteo_vars) > 0)
      locs <- active_locations()
      wide_df <- data.frame(date = dates_vec, stringsAsFactors = FALSE)
      for (m_var in input$meteo_vars) {
        for (i in seq_len(nrow(locs))) {
          vals <- round(extract_nc_1d(nc_meteo_conn, m_var, nc_met_lons, nc_met_lats, locs$lon[i], locs$lat[i]), 4)
          col_name <- make.unique(make.names(paste0(m_var, "_", locs$name[i])))
          wide_df[[col_name]] <- vals
        }
      }
      write.csv(wide_df, file, row.names = FALSE)
    }
  )
}

shinyApp(ui = ui, server = server)
