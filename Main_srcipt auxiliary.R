library(shiny)
library(readxl)
library(dplyr)
library(meta)
library(grid)
library(metafor)   # loaded after meta, same order as your PDF script

# ============================================================
# 1. OUTCOME MAP
# ============================================================

outcome_map <- list(
  ACM = list(
    label = "All-cause mortality",
    event_e = "ACM_low", event_c = "ACM_control",
    n_e = "nTOT_low", n_c = "nTOT_control"
  ),
  CVM = list(
    label = "Cardiovascular mortality",
    event_e = "CVM_low", event_c = "CVM_control",
    n_e = "nTOT_low", n_c = "nTOT_control"
  ),
  MCVE = list(
    label = "Major cardiovascular events",
    event_e = "MCVE_low", event_c = "MCVE_control",
    n_e = "nTOT_low", n_c = "nTOT_control"
  ),
  stroke = list(
    label = "Stroke",
    event_e = "stroke_low", event_c = "stroke_control",
    n_e = "nTOT_low", n_c = "nTOT_control"
  ),
  kidney = list(
    label = "Loss of kidney function",
    event_e = "kidney_low", event_c = "kidney_control",
    n_e = "nTOT_kidney_low", n_c = "nTOT_kidney_control"
  ),
  syncope = list(
    label = "Syncope",
    event_e = "syncope_low", event_c = "syncope_control",
    n_e = "nTOT_low", n_c = "nTOT_control"
  ),
  ortho = list(
    label = "Orthostatic hypotension",
    event_e = "ortho_low", event_c = "ortho_control",
    n_e = "nTOT_ortho_low", n_c = "nTOT_ortho_control"
  ),
  falls = list(
    label = "Falls",
    event_e = "falls_low", event_c = "falls_control",
    n_e = "nTOT_falls_low", n_c = "nTOT_falls_control"
  )
)

# Descriptive columns shown in the forest plot (added to the meta object if present)
desc_vars <- c("age (mean)", "female (%)", "high CV risk (%)", "DM (%)",
               "lower SBP goal", "higher SBP goal")

plot_labels <- c(forest = "Forest plot",
                 funnel = "Funnel plot",
                 bubble = "Bubble plot (meta-regression)")

# ============================================================
# 2. USER INTERFACE
# ============================================================

ui <- fluidPage(
  
  titlePanel("Forest Plot Meta-Analysis: BP Goals Outcomes"),
  
  sidebarLayout(
    
    sidebarPanel(
      
      fileInput("merged_file", "Upload Merged Dataset (Excel)", accept = ".xlsx"),
      
      hr(),
      
      selectInput("outcome", "Select Outcome", choices = names(outcome_map)),
      
      br(),
      
      actionButton("download_btn", "Preview & Download Plot",
                   class = "btn-primary")
    ),
    
    mainPanel(
      
      tabsetPanel(
        
        id = "tabs",
        
        # --------------------------------
        # FOREST PLOT TAB
        # --------------------------------
        tabPanel(
          "Forest Plot",
          plotOutput("forest_plot", height = "900px")
        ),
        
        # --------------------------------
        # FUNNEL & BUBBLE TAB
        # --------------------------------
        tabPanel(
          "Funnel & Bubble",
          
          tabsetPanel(
            id = "fb_tabs",
            
            tabPanel(
              "Funnel plot",
              br(),
              plotOutput("funnel_plot", height = "650px"),
              br(),
              h5("Egger's test for small-study effects"),
              verbatimTextOutput("egger_test")
            ),
            
            tabPanel(
              "Bubble plot",
              br(),
              plotOutput("bubble_plot", height = "550px"),
              br(),
              p(em("Random-effects meta-regression of log risk ratio on target SBP.",
                   "Studies with 0 events in both arms are excluded;",
                   "bubble size reflects study precision."))
            )
          )
        ),
        
        # --------------------------------
        # META-REGRESSION TAB
        # --------------------------------
        tabPanel(
          "Meta-Regression",
          br(),
          h4("Random-Effects Meta-Regression"),
          textOutput("regression_outcome"),
          br(),
          h5("Meta-Regression Summary"),
          tableOutput("metareg_table"),
          br(),
          h5("Model Information"),
          tableOutput("model_info"),
          br(),
          verbatimTextOutput("metareg_summary")
        ),
        
        # --------------------------------
        # PREVIEW TAB
        # --------------------------------
        tabPanel("Preview", uiOutput("preview_ui"))
      )
    )
  )
)

# ============================================================
# 3. SERVER
# ============================================================

server <- function(input, output, session) {
  
  # ==========================================================
  # DATA CLEANING
  # ==========================================================
  
  data_clean <- reactive({
    
    req(input$merged_file)
    
    df <- read_excel(input$merged_file$datapath)
    
    for (out in names(outcome_map)) {
      cfg <- outcome_map[[out]]
      for (col_name in c(cfg$event_e, cfg$event_c, cfg$n_e, cfg$n_c)) {
        if (col_name %in% names(df)) df[[col_name]] <- as.numeric(df[[col_name]])
      }
    }
    
    if ("target" %in% names(df)) df$target <- as.numeric(df$target)
    
    df
  })
  
  # ==========================================================
  # SELECTED OUTCOME DATA
  # ==========================================================
  
  outcome_data <- reactive({
    
    req(input$outcome)
    
    df  <- data_clean()
    cfg <- outcome_map[[input$outcome]]
    
    required_cols <- c("Study", cfg$event_e, cfg$event_c, cfg$n_e, cfg$n_c)
    
    validate(
      need(
        all(required_cols %in% names(df)),
        paste("Missing required columns:",
              paste(setdiff(required_cols, names(df)), collapse = ", "))
      )
    )
    
    df %>%
      filter(
        !is.na(.data[[cfg$event_e]]),
        !is.na(.data[[cfg$event_c]]),
        !is.na(.data[[cfg$n_e]]),
        !is.na(.data[[cfg$n_c]])
      )
  })
  
  # ==========================================================
  # META-ANALYSIS
  # ==========================================================
  
  meta_obj <- reactive({
    
    df_sub <- outcome_data()
    
    validate(need(nrow(df_sub) >= 2,
                  "At least two studies are required for meta-analysis."))
    
    cfg <- outcome_map[[input$outcome]]
    
    m <- metabin(
      event.e = df_sub[[cfg$event_e]],
      n.e     = df_sub[[cfg$n_e]],
      event.c = df_sub[[cfg$event_c]],
      n.c     = df_sub[[cfg$n_c]],
      studlab = df_sub$Study,
      data    = df_sub,
      sm      = "RR",
      method  = "Inverse",
      common  = FALSE,
      random  = TRUE,
      method.tau = "REML",
      incr    = "TACC"
    )
    
    # Add descriptive variables to the meta object (as in the PDF script)
    for (v in intersect(desc_vars, names(df_sub))) m[[v]] <- df_sub[[v]]
    
    m
  })
  
  # ==========================================================
  # META-REGRESSION (meta package, used in the Meta-Regression tab)
  # ==========================================================
  
  metareg_obj <- reactive({
    
    df_sub <- outcome_data()
    
    validate(need("target" %in% names(df_sub),
                  "The target moderator column is missing from the dataset."))
    
    data_sbp <- df_sub %>%
      filter(!is.na(target)) %>%
      mutate(target = as.numeric(target))
    
    validate(need(nrow(data_sbp) >= 3,
                  "At least three studies with non-missing target values are required for meta-regression."))
    
    cfg <- outcome_map[[input$outcome]]
    
    meta_reg_data <- metabin(
      event.e = data_sbp[[cfg$event_e]],
      n.e     = data_sbp[[cfg$n_e]],
      event.c = data_sbp[[cfg$event_c]],
      n.c     = data_sbp[[cfg$n_c]],
      studlab = data_sbp$Study,
      data    = data_sbp,
      sm      = "RR",
      method  = "Inverse",
      common  = FALSE,
      random  = TRUE,
      method.tau = "REML",
      incr    = "TACC"
    )
    
    metareg(meta_reg_data, ~ target)
  })
  
  output$metareg_table <- renderTable({
    mr <- metareg_obj()
    sm <- summary(mr)
    coefficients <- as.data.frame(sm$beta)
    coefficients$Term <- rownames(coefficients)
    coefficients %>% select(Term, everything())
  }, rownames = FALSE, digits = 4)
  
  output$model_info <- renderTable({
    mr <- metareg_obj()
    data.frame(
      Parameter = c("Number of studies", "Moderator", "Tau-squared",
                    "Residual heterogeneity", "R-squared"),
      Value = c(
        mr$k,
        "target",
        round(mr$tau2, 5),
        round(mr$QE, 4),
        if (!is.null(mr$R2)) paste0(round(mr$R2, 2), "%") else "Not available"
      )
    )
  }, rownames = FALSE)
  
  output$metareg_summary <- renderPrint({ summary(metareg_obj()) })
  
  output$regression_outcome <- renderText({
    paste("Selected outcome:", outcome_map[[input$outcome]]$label)
  })
  
  # ==========================================================
  # BUBBLE PLOT MODEL (metafor, as in the PDF script)
  # ==========================================================
  
  bubble_fit <- reactive({
    
    d   <- outcome_data()
    cfg <- outcome_map[[input$outcome]]
    
    validate(need("target" %in% names(d),
                  "The target moderator column is missing from the dataset."))
    
    # keep studies with a target; remove 0/0 studies (they break log RR)
    d <- d %>%
      filter(!is.na(target)) %>%
      filter(!(.data[[cfg$event_e]] == 0 & .data[[cfg$event_c]] == 0))
    
    validate(
      need(nrow(d) >= 3,
           "At least three studies with a target value and events are required for the bubble plot."),
      need(length(unique(d$target)) >= 2,
           "The target values do not vary, so a meta-regression cannot be fitted.")
    )
    
    dat <- metafor::escalc(
      measure = "RR",
      ai = d[[cfg$event_e]], bi = d[[cfg$n_e]] - d[[cfg$event_e]],
      ci = d[[cfg$event_c]], di = d[[cfg$n_c]] - d[[cfg$event_c]]
    )
    dat <- as.data.frame(dat)
    dat$target <- d$target
    
    res <- tryCatch(
      metafor::rma(yi, vi, mods = ~ target, data = dat, method = "REML"),
      error = function(e) e
    )
    
    validate(need(!inherits(res, "error"),
                  paste("Meta-regression could not be fitted:",
                        if (inherits(res, "error")) conditionMessage(res) else "")))
    
    res
  })
  
  # ==========================================================
  # PLOT DRAWING FUNCTIONS
  # ==========================================================
  
  render_forest <- function() {
    
    m <- meta_obj()
    
    possible_leftcols <- c("studlab", "event.e", "n.e", "event.c", "n.c", desc_vars)
    all_leftlabs <- c("Study", "Events", "Total", "Events", "Total",
                      "Age (mean)", "Female (%)", "High CV risk (%)", "DM (%)",
                      "Lower SBP goal", "Higher SBP goal")
    
    keep <- possible_leftcols %in% names(m)
    
    forest(
      m,
      label.e = "Lower SBP/DBP goals",
      label.c = "Higher SBP/DBP goals",
      leftcols = possible_leftcols[keep],
      leftlabs = all_leftlabs[keep],
      comb.fixed = FALSE,
      comb.random = TRUE,
      print.study.ci = TRUE,
      showweights = TRUE,
      digits = 2,
      colgap.left = "8.8mm",
      fontsize = 9,
      xlim = c(0.1, 10),
      pooled.events = TRUE,
      print.I2.ci = TRUE,
      print.tau2 = TRUE,
      overall.hetstat = TRUE,
      test.overall = TRUE,
      main = ""
    )
    
    grid.text(
      paste0("Outcome: ", outcome_map[[input$outcome]]$label),
      x = unit(0.5, "npc"), y = unit(0.98, "npc"),
      gp = gpar(fontsize = 13, fontface = "bold")
    )
  }
  
  render_funnel <- function() {
    
    m <- meta_obj()
    
    funnel(
      m,
      common = FALSE,
      xlab = "Risk Ratio",
      studlab = FALSE,
      contour = c(0.9, 0.95, 0.99),
      col.contour = c("gray50", "gray75", "gray90")
    )
    
    title(main = paste0("Outcome: ", outcome_map[[input$outcome]]$label))
  }
  
  render_bubble <- function() {
    
    res <- bubble_fit()
    cfg <- outcome_map[[input$outcome]]
    
    # Study weights for bubble sizes (as in the PDF script)
    wi <- 1 / sqrt(res$vi)
    size <- if (max(wi) > min(wi)) {
      1 + 3 * (wi - min(wi)) / (max(wi) - min(wi))
    } else {
      rep(2, length(wi))
    }
    
    metafor::regplot(
      res,
      mod = "target",
      main = paste(cfg$label, "vs SBP goal"),
      ylab = "Log Risk Ratio",
      xlab = "Target SBP (mmHg)",
      pch = 21,
      psize = size,
      level = 0.95,
      grid = TRUE
    )
  }
  
  draw_plot <- function(type) {
    switch(type,
           forest = render_forest(),
           funnel = render_funnel(),
           bubble = render_bubble())
  }
  
  # ==========================================================
  # ON-SCREEN PLOTS
  # ==========================================================
  
  output$forest_plot  <- renderPlot({ render_forest() })
  output$funnel_plot  <- renderPlot({ render_funnel() })
  output$bubble_plot  <- renderPlot({ render_bubble() })
  
  output$egger_test <- renderPrint({
    m <- meta_obj()
    if (m$k < 10) {
      cat("Egger's test (metabias) requires at least 10 studies.\n",
          "This outcome has ", m$k, " studies.\n", sep = "")
    } else {
      tryCatch(print(metabias(m)),
               error = function(e) cat("Test could not be computed:", conditionMessage(e), "\n"))
    }
  })
  
  # ==========================================================
  # PREVIEW / EXPORT SETTINGS
  # ==========================================================
  
  preview <- reactiveValues(show = FALSE, plot = "forest", w = 10, h = 9)
  
  # remembered dimensions per plot type (cleared when the outcome changes)
  dims_store <- reactiveValues()
  
  observeEvent(input$outcome, {
    for (nm in names(plot_labels)) dims_store[[nm]] <- NULL
  }, ignoreInit = TRUE)
  
  # Starting dimensions follow your PDF script:
  # forest 16 wide, funnel 10 x 10, bubble 10 x 7
  default_dims <- function(type) {
    switch(type,
           forest = {
             k <- tryCatch(nrow(outcome_data()), error = function(e) NA)
             h <- if (is.na(k)) 6 else round(max(3, 2 + 0.25 * k), 1)
             list(w = 16, h = h)
           },
           funnel = list(w = 10, h = 10),
           bubble = list(w = 10, h = 7))
  }
  
  get_dims <- function(type) {
    stored <- dims_store[[type]]
    if (!is.null(stored)) stored else default_dims(type)
  }
  
  # Default plot in the dialog = the plot you are currently looking at
  current_plot <- reactive({
    if (identical(input$tabs, "Funnel & Bubble")) {
      if (identical(input$fb_tabs, "Bubble plot")) "bubble" else "funnel"
    } else if (identical(input$tabs, "Preview")) {
      preview$plot
    } else {
      "forest"
    }
  })
  
  # ==========================================================
  # EXPORT DIALOG
  # ==========================================================
  
  observeEvent(input$download_btn, {
    
    req(input$merged_file)
    
    sel <- current_plot()
    d   <- get_dims(sel)
    
    showModal(modalDialog(
      title = "Export Plot",
      
      selectInput("which_plot", "Plot to export",
                  choices = setNames(names(plot_labels), plot_labels),
                  selected = sel),
      
      numericInput("w", "Width (inches)",  d$w, min = 4, max = 40, step = 0.5),
      numericInput("h", "Height (inches)", d$h, min = 2, max = 40, step = 0.5),
      
      footer = tagList(
        modalButton("Cancel"),
        actionButton("do_preview", "Preview & Download")
      )
    ))
  })
  
  # Switching the plot inside the dialog loads that plot's dimensions
  observeEvent(input$which_plot, {
    d <- get_dims(input$which_plot)
    updateNumericInput(session, "w", value = d$w)
    updateNumericInput(session, "h", value = d$h)
  })
  
  observeEvent(input$do_preview, {
    
    req(input$w, input$h, input$which_plot)
    
    w <- min(max(input$w, 4), 40)
    h <- min(max(input$h, 2), 40)
    
    dims_store[[input$which_plot]] <- list(w = w, h = h)
    
    preview$plot <- input$which_plot
    preview$w    <- w
    preview$h    <- h
    preview$show <- TRUE
    
    removeModal()
    updateTabsetPanel(session, "tabs", selected = "Preview")
  })
  
  # ==========================================================
  # PREVIEW TAB
  # ==========================================================
  
  output$preview_ui <- renderUI({
    
    if (!preview$show) {
      return(p(em("Click 'Preview & Download Plot' in the sidebar, choose the plot",
                  "and its dimensions, then press 'Preview & Download'.")))
    }
    
    tagList(
      
      h4(sprintf("Preview: %s (%.1f \u00d7 %.1f inches)",
                 plot_labels[[preview$plot]], preview$w, preview$h)),
      
      p(em("The red border shows the export boundary. To change the size,",
           "reopen the dialog from the sidebar.")),
      
      downloadButton("download_png",  "PNG (300 dpi)"),
      downloadButton("download_pdf",  "PDF"),
      downloadButton("download_tiff", "TIFF (300 dpi)"),
      actionButton("back_btn", "Back", class = "btn btn-secondary"),
      
      br(), br(),
      
      div(style = "overflow: auto; border: 3px solid red; display: inline-block; max-width: 100%;",
          plotOutput("preview_plot", width = "auto", height = "auto"))
    )
  })
  
  # Drawn at 72 px per inch so the layout matches the exported file
  output$preview_plot <- renderPlot({
    req(preview$show)
    draw_plot(preview$plot)
  },
  width  = function() round(req(preview$w) * 72),
  height = function() round(req(preview$h) * 72),
  res = 72)
  
  # ==========================================================
  # DOWNLOADS
  # ==========================================================
  
  save_plot <- function(file, type, w, h, fmt) {
    switch(fmt,
           png  = png(file, width = w * 300, height = h * 300, res = 300),
           pdf  = pdf(file, width = w, height = h),
           tiff = tiff(file, width = w, height = h, units = "in",
                       res = 300, compression = "lzw"))
    on.exit(dev.off(), add = TRUE)
    draw_plot(type)
  }
  
  file_name <- function(ext) {
    paste0(preview$plot, "_", gsub(" ", "_", input$outcome), "_",
           format(Sys.time(), "%Y%m%d"), ".", ext)
  }
  
  output$download_png <- downloadHandler(
    filename = function() file_name("png"),
    content  = function(file) save_plot(file, preview$plot, preview$w, preview$h, "png")
  )
  
  output$download_pdf <- downloadHandler(
    filename = function() file_name("pdf"),
    content  = function(file) save_plot(file, preview$plot, preview$w, preview$h, "pdf")
  )
  
  output$download_tiff <- downloadHandler(
    filename = function() file_name("tiff"),
    content  = function(file) save_plot(file, preview$plot, preview$w, preview$h, "tiff")
  )
  
  # ==========================================================
  # BACK BUTTON
  # ==========================================================
  
  observeEvent(input$back_btn, {
    if (preview$plot == "forest") {
      updateTabsetPanel(session, "tabs", selected = "Forest Plot")
    } else {
      updateTabsetPanel(session, "tabs", selected = "Funnel & Bubble")
      updateTabsetPanel(session, "fb_tabs",
                        selected = if (preview$plot == "bubble") "Bubble plot" else "Funnel plot")
    }
  })
}

# ============================================================
# 4. RUN APPLICATION
# ============================================================

shinyApp(ui, server)

