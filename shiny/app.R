# =====================================================================
# shiny/app.R : dashboard interaktif di atas SQLite (read-only)
# Jalankan dari root proyek:  shiny::runApp("shiny")
# Uji tanpa API :  python3 tests/mock_db.py ; AMR_DB=db/amr_kp_mock.sqlite  lalu runApp
# =====================================================================
library(shiny); library(bslib); library(DBI); library(RSQLite); library(dplyr); library(ggplot2); library(DT)

db_path <- Sys.getenv("AMR_DB", "db/amr_kp.sqlite")
if (!file.exists(db_path)) db_path <- file.path("..", db_path)
stopifnot("Database tidak ditemukan. Jalankan pipeline (R/04) atau tests/mock_db.py dulu." = file.exists(db_path))
con <- dbConnect(RSQLite::SQLite(), db_path, flags = RSQLite::SQLITE_RO)
onStop(function() dbDisconnect(con))

iso  <- dbGetQuery(con, "SELECT * FROM v_isolate")
iso$mdr_lab <- ifelse(is.na(iso$mdr), "Belum teruji", ifelse(iso$mdr == 1, "MDR", "Non-MDR"))
cls  <- dbGetQuery(con, "SELECT * FROM summary_class_area_period")
pres <- dbGetQuery(con, "SELECT * FROM v_gene_presence")
ref  <- dbGetQuery(con, "SELECT * FROM gene_family_ref")
hm   <- dbGetQuery(con, "SELECT p.gene_family, a.antibiotic, COUNT(*) AS n_tested, SUM(a.phenotype='Resistant') AS n_res
                         FROM v_gene_presence p JOIN genome_amr a ON a.genome_id = p.genome_id AND a.evidence = 'Laboratory'
                         GROUP BY p.gene_family, a.antibiotic")
etl  <- dbGetQuery(con, "SELECT * FROM etl_log ORDER BY ts DESC LIMIT 500")
yrs  <- range(iso$collection_year, na.rm = TRUE)
pal  <- c(MDR = "#c0392b", `Non-MDR` = "#2e86c1", `Belum teruji` = "grey75")
example_sql <- "SELECT gene_family, COUNT(*) AS n_isolat\nFROM v_gene_presence\nGROUP BY gene_family\nORDER BY n_isolat DESC\nLIMIT 15"

ui <- page_navbar(
  title = "Resistensi antibiotik Klebsiella pneumoniae", theme = bs_theme(bootswatch = "flatly"),
  sidebar = sidebar(width = 280,
    sliderInput("years", "Tahun koleksi", yrs[1], yrs[2], c(yrs[1], yrs[2]), sep = ""),
    checkboxGroupInput("area", "Wilayah", c("Southeast Asia", "Rest of world", "Unknown"), c("Southeast Asia", "Rest of world")),
    radioButtons("mdr", "Resistensi (MDR = resisten >= 3 kelas obat)", c("Semua", "MDR", "Non-MDR"), "Semua"),
    sliderInput("topn", "Jumlah gen ditampilkan", 5, 20, 10)),
  nav_panel("Ringkasan",
    layout_columns(value_box("Isolat terpilih", textOutput("v_n")), value_box("MDR", textOutput("v_cr")),
                   value_box("Asia Tenggara", textOutput("v_sea")), value_box("Negara", textOutput("v_ctry"))),
    card(card_header("Isolat per tahun"), plotOutput("p_year", height = 300))),
  nav_panel("Prevalensi gen",
    card(plotOutput("p_prev", height = 380)), card(DTOutput("t_prev"))),
  nav_panel("Tren",
    selectInput("genes", "Gen", sort(unique(pres$gene_family)), intersect(c("CTX-M", "KPC", "NDM"), unique(pres$gene_family)), multiple = TRUE),
    card(plotOutput("p_trend", height = 400))),
  nav_panel("Fenotipe per kelas obat", card(plotOutput("p_cls", height = 420))),
  nav_panel("Gen x antibiotik",
    sliderInput("minn", "Minimal isolat teruji", 5, 100, 20),
    card(plotOutput("p_hm", height = 480))),
  nav_panel("Isolat", card(DTOutput("t_iso"))),
  nav_panel("SQL editor",
    card(card_header("Tulis query SELECT/WITH (database read-only, 1 statement)"),
         textAreaInput("sql", NULL, example_sql, rows = 6, width = "100%"),
         actionButton("run", "Jalankan", class = "btn-primary"),
         helpText("Tabel/view: ", paste(dbListTables(con), collapse = ", "))),
    card(DTOutput("t_sql"))),
  nav_panel("Sumber data", card(card_header("Jejak akses REST API (etl_log)"), DTOutput("t_etl")))
)

server <- function(input, output, session) {
  fil <- reactive({
    d <- iso |> filter(is.na(collection_year) | (collection_year >= input$years[1] & collection_year <= input$years[2]), area %in% input$area)
    if (input$mdr != "Semua") d <- filter(d, mdr_lab == input$mdr)
    d
  })
  output$v_n    <- renderText(format(nrow(fil()), big.mark = "."))
  output$v_cr   <- renderText(format(sum(fil()$mdr == 1, na.rm = TRUE), big.mark = "."))
  output$v_sea  <- renderText(format(sum(fil()$area == "Southeast Asia"), big.mark = "."))
  output$v_ctry <- renderText(length(unique(na.omit(fil()$country))))
  output$p_year <- renderPlot({
    d <- fil() |> filter(!is.na(collection_year)) |> count(collection_year, mdr_lab)
    validate(need(nrow(d) > 0, "Tidak ada data"))
    ggplot(d, aes(collection_year, n, fill = mdr_lab)) + geom_col() + scale_fill_manual(values = pal) +
      labs(x = "Tahun", y = "Isolat", fill = NULL) + theme_minimal(base_size = 13)
  })
  prev <- reactive({
    d <- fil() |> filter(n_gene_families > 0); n <- nrow(d); validate(need(n > 0, "Tidak ada isolat beranotasi pada filter ini"))
    pres |> semi_join(d, by = "genome_id") |> count(gene_family, name = "n_gene") |>
      mutate(n_isolat = n, prevalensi = round(100 * n_gene / n, 1)) |> left_join(select(ref, gene_family, carbapenemase), by = "gene_family") |>
      slice_max(prevalensi, n = input$topn, with_ties = FALSE)
  })
  output$p_prev <- renderPlot({
    ggplot(prev(), aes(reorder(gene_family, prevalensi), prevalensi, fill = factor(carbapenemase, labels = c("lainnya", "karbapenemase")))) +
      geom_col() + coord_flip() + scale_fill_manual(values = c(lainnya = "#7f8c8d", karbapenemase = "#c0392b")) +
      labs(x = NULL, y = "Prevalensi (%)", fill = NULL) + theme_minimal(base_size = 13)
  })
  output$t_prev <- renderDT(datatable(prev(), options = list(pageLength = 10), rownames = FALSE))
  output$p_trend <- renderPlot({
    req(input$genes)
    d <- iso |> filter(n_gene_families > 0, !is.na(period), area %in% input$area, area != "Unknown")
    if (input$mdr != "Semua") d <- filter(d, mdr_lab == input$mdr)
    den <- count(d, area, period, name = "n")
    num <- pres |> filter(gene_family %in% input$genes) |> inner_join(select(d, genome_id, area, period), by = "genome_id") |> count(area, period, gene_family, name = "k")
    r <- inner_join(num, den, by = c("area", "period")) |> mutate(prev = 100 * k / n)
    validate(need(nrow(r) > 0, "Tidak ada data"))
    ggplot(r, aes(period, prev, colour = gene_family, group = gene_family)) + geom_line() + geom_point() + facet_wrap(~area) +
      labs(x = "Periode", y = "Prevalensi (%)", colour = NULL) + theme_minimal(base_size = 13) + theme(axis.text.x = element_text(angle = 45, hjust = 1))
  })
  output$p_cls <- renderPlot({
    d <- cls |> filter(area %in% c("Southeast Asia", "Rest of world")) |> group_by(drug_class, area) |>
      summarise(n = sum(n_tested), r = sum(n_resistant), .groups = "drop") |> filter(n >= 20) |> mutate(pct = 100 * r / n)
    validate(need(nrow(d) > 0, "Tidak ada data"))
    ggplot(d, aes(reorder(drug_class, pct), pct, fill = area)) + geom_col(position = "dodge") + coord_flip() +
      labs(x = NULL, y = "% isolat resisten (uji laboratorium)", fill = NULL) + theme_minimal(base_size = 13)
  })
  output$p_hm <- renderPlot({
    d <- hm |> filter(n_tested >= input$minn) |> mutate(pct = 100 * n_res / n_tested); validate(need(nrow(d) > 0, "Turunkan batas minimal"))
    ggplot(d, aes(antibiotic, gene_family, fill = pct)) + geom_tile(colour = "white") + geom_text(aes(label = round(pct)), size = 3) +
      scale_fill_gradient(low = "white", high = "#c0392b", limits = c(0, 100)) + labs(x = NULL, y = NULL, fill = "% resisten") +
      theme_minimal(base_size = 13) + theme(axis.text.x = element_text(angle = 45, hjust = 1))
  })
  output$t_iso <- renderDT(datatable(select(fil(), genome_id, genome_name, mlst, country, region, collection_year, n_classes_r, mdr_lab, n_gene_families),
                                     filter = "top", options = list(pageLength = 15), rownames = FALSE))
  sql_res <- eventReactive(input$run, {
    q <- trimws(input$sql)
    validate(need(grepl("^(select|with|explain)\\b", tolower(q)), "Hanya SELECT / WITH / EXPLAIN."),
             need(!grepl(";\\s*\\S", q), "Hanya satu statement."))
    r <- tryCatch(dbGetQuery(con, q), error = function(e) e)
    validate(need(!inherits(r, "error"), if (inherits(r, "error")) conditionMessage(r) else ""))
    head(r, 1000)
  })
  output$t_sql <- renderDT(datatable(sql_res(), options = list(pageLength = 15), rownames = FALSE))
  output$t_etl <- renderDT(datatable(etl, options = list(pageLength = 15, scrollX = TRUE), rownames = FALSE))
}
shinyApp(ui, server)
