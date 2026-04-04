# ht_dss.R
# Advanced R Shiny Frontend for Hormone Therapy Candidacy Prediction
# Dark medical theme, 3-tab layout, multiple models, and interactive gauge.

library(shiny)
library(shinydashboard)
library(shinyWidgets)
library(plotly)
library(DT)
library(caret)
library(dplyr)
library(fastDummies)
library(pROC)
library(png)
library(rlang)

# -------------------------------------------------------------
# 1. Load Data, Models, and Evaluation Results 
# -------------------------------------------------------------
get_dat <- function() {
  readRDS("integrated_dat.RDS")
}

get_labels <- function() {
  readRDS("integrated_labels.RDS")
}

get_test_data <- function() {
  readRDS("test_data.RDS")
}

# The single original model (fallback) and datasets
dat <- get_dat()
labels <- get_labels()

# Check and arrange predictor variables: GENOMIC_SCORE must be first
if ("GENOMIC_SCORE" %in% colnames(dat)) {
  dat <- dat %>% select(GENOMIC_SCORE, everything())
}

# Base prototype for prediction input state
prototype <- dat[1, , drop = FALSE]

# Load models and optional dummy encoding object
models_list <- tryCatch({
  readRDS("model_comparison.RDS")
}, error = function(e) { NULL })

dummy_model <- tryCatch({
  readRDS("dummy_model.RDS")
}, error = function(e) { NULL })

# Fallback fake if the file isn't generated yet or testing phase
model_choices <- if(!is.null(models_list)) names(models_list) else c("Logistic Regression (Not Loaded)")

# Load evaluation results
eval_results <- tryCatch({
  read.csv("eval_results.csv", stringsAsFactors = FALSE)
}, error = function(e) { NULL })

test_data <- tryCatch({
  get_test_data()
}, error = function(e) { NULL })

# -------------------------------------------------------------
# 2. Dynamically Generate Input Widgets for 17+ Features
# -------------------------------------------------------------
types <- unlist(lapply(dat, class))
f_names <- names(types)
widgets <- list()

for (i in 1:length(types)) {
  fn <- f_names[i]
  
  if (types[i] %in% c("numeric", "integer")) {
    low_raw <- suppressWarnings(min(dat[, fn], na.rm = TRUE))
    high_raw <- suppressWarnings(max(dat[, fn], na.rm = TRUE))
    
    if (types[i] == "integer" || fn == "AGE_AT_DIAGNOSIS") {
      low <- if (is.finite(low_raw)) floor(low_raw) else 0
      high <- if (is.finite(high_raw)) ceiling(high_raw) else 100
      default_val <- low
      step_val <- 1
    } else {
      low <- if (is.finite(low_raw)) round(low_raw, 3) else 0
      high <- if (is.finite(high_raw)) round(high_raw, 3) else 1
      if (identical(low, high)) {
        high <- low + 0.001
      }
      default_val <- low
      step_val <- round((high - low) / 100, 3)
      if (!is.finite(step_val) || step_val <= 0) {
        step_val <- 0.001
      }
    }
    
    widgets[[i]] <- sliderInput(
      inputId = fn,
      label = fn,
      min = low,
      max = high,
      value = default_val,
      step = step_val,
      round = if (types[i] == "integer" || fn == "AGE_AT_DIAGNOSIS") 0 else 3,
      ticks = FALSE,
      sep = "",
      width = '100%'
    )
  } else if (types[i] %in% c("character", "factor")) {
    opts <- unique(na.omit(dat[, fn]))
    widgets[[i]] <- pickerInput(
      inputId = fn,
      label = fn,
      choices = opts,
      options = list(style = "btn-primary"),
      width = '100%'
    )
  }
}

# -------------------------------------------------------------
# 3. UI Dashboard Definition
# -------------------------------------------------------------
ui <- dashboardPage(
  skin = "black", # Dark Medical Theme vibe
  dashboardHeader(title = "Hormone Therapy DSS", titleWidth = 300),
  
  # Sidebar Navigation
  dashboardSidebar(
    width = 300,
    sidebarMenu(
      menuItem("Patient Input", tabName = "patient_input", icon = icon("user-md")),
      menuItem("Model Comparison", tabName = "model_compare", icon = icon("chart-bar")),
      menuItem("About", tabName = "about", icon = icon("info-circle"))
    )
  ),
  
  # Body Content
  dashboardBody(
    # Custom CSS for dark dashboard highlights
    tags$head(
      tags$style(HTML("
        .skin-black .main-header .logo { background-color: #1f2d3d; color: #fff; border-bottom: 0 solid transparent; }
        .skin-black .main-header .navbar { background-color: #2c3e50; }
        .skin-black .left-side, .skin-black .main-sidebar { background-color: #34495e; }
        .content-wrapper, .right-side { background-color: #ebf0f5; }
        .box.box-solid.box-primary > .box-header { background-color: #2c3e50; }
        .box { border-radius: 4px; box-shadow: 0 4px 8px rgba(0,0,0,0.1); }
      "))
    ),
    tags$head(
      tags$style(HTML("\n        .form-group.shiny-input-container { overflow: visible; }\n        .irs { margin-left: 8px; margin-right: 12px; }\n        .irs-single, .irs-from, .irs-to { min-width: 46px; text-align: center; }\n        .irs-min, .irs-max { display: none !important; }\n      "))
    ),
    
    tabItems(
      # TAB 1: Patient Input
      tabItem(tabName = "patient_input",
              fluidRow(
                column(width = 8,
                       box(
                         title = "Clinical & Genomic Inputs", width = NULL, status = "primary", solidHeader = TRUE,
                         p("Adjust patient parameters below (variables auto-populated with dataset baselines)."),
                         # We split the 17+ widgets into two equal columns for a much cleaner layout
                         fluidRow(
                           column(width = 6, 
                                  div(style = "max-height: 600px; overflow-y: auto; padding-right: 15px;",
                                      exec("tagList", !!!widgets[1:ceiling(length(widgets)/2)])
                                  )
                           ),
                           column(width = 6,
                                  div(style = "max-height: 600px; overflow-y: auto; padding-right: 15px;",
                                      exec("tagList", !!!widgets[(ceiling(length(widgets)/2)+1):length(widgets)])
                                  )
                           )
                         )
                       )
                ),
                column(width = 4,
                       box(
                         title = "Prediction Settings & Output", width = NULL, status = "warning", solidHeader = TRUE,
                         
                         selectInput("selected_model", "Select ML Model:", choices = model_choices),
                         
                         actionBttn(
                           inputId = "run_pred",
                           label = "Run Prediction", 
                           style = "material-flat",
                           color = "primary",
                           icon = icon("play"),
                           block = TRUE
                         ),
                         br(), br(),
                         
                         # Loading Spinner wrapped around the interactive gauge
                         shinycssloaders::withSpinner(
                           plotlyOutput("prob_gauge", height = "320px"),
                           type = 8, color = "#2c3e50"
                         ),
                         
                         h3(textOutput("pred_text"), align = "center", style = "font-weight: bold; color: #2c3e50; font-size: 38px; line-height: 1.2;")
                       )
                )
              )
      ),
      
      # TAB 2: Model Comparison
      tabItem(tabName = "model_compare",
              h2("Machine Learning Model Performance"),
              fluidRow(
                box(title = "Models to Compare", width = 12, status = "warning", solidHeader = TRUE,
                    pickerInput(
                      inputId = "compare_models",
                      label = "Select one or more models:",
                      choices = model_choices,
                      selected = model_choices,
                      multiple = TRUE,
                      options = list(
                        `actions-box` = TRUE,
                        `selected-text-format` = "count > 2"
                      ),
                      width = "100%"
                    ),
                    actionBttn(
                      inputId = "clear_compare",
                      label = "Clear Comparison",
                      style = "material-flat",
                      color = "danger",
                      icon = icon("trash"),
                      block = FALSE
                    )
                )
              ),
              fluidRow(
                box(title = "Clinical Recommendation", width = 12, status = "success", solidHeader = TRUE,
                    p(em("After each Run Prediction, models are ranked for this patient context using local neighborhood metrics and confidence.")),
                    h4(textOutput("recommend_text")),
                    DTOutput("recommend_table")
                )
              ),
              fluidRow(
                box(title = "Metrics Comparison Table", width = 12, status = "info", solidHeader = TRUE,
                    p(em("Before Run Prediction: validation-set metrics. After Run Prediction: local patient-context metrics computed from similar cases. Current_Prediction_Percent always reflects current input.")),
                    DTOutput("eval_table")
                )
              ),
              fluidRow(
                box(title = "Performance Metrics (Bar Chart)", width = 6, status = "primary", solidHeader = TRUE,
                    plotlyOutput("metrics_bar")
                ),
                box(title = "ROC Curve Overlay", width = 6, status = "primary", solidHeader = TRUE,
                    plotlyOutput("roc_curve_out")
                )
              )
      ),
      
      # TAB 3: About
      tabItem(tabName = "about",
              box(title = "About Project", width = 8, status = "primary", solidHeader = TRUE,
                  h3("Hormone Therapy Candidacy Prediction CDSS"),
                  p("This application serves as a Clinical Decision Support System (CDSS) for predicting the probability that a breast cancer patient should receive hormone therapy."),
                  
                  h4("Dataset Citation"),
                  p("Models are trained on the BRCA Metabric dataset:"),
                  p(em("Curtis et al. 2012, Nature. 'The genomic and transcriptomic architecture of 2,000 breast tumours reveals novel subgroups.'")),
                  
                  h4("Methodology Summary"),
                  p("The system utilizes multiple Machine Learning models (Logistic Regression, Random Forest, XGBoost, SVM) structured within a 5-fold cross-validation pipeline. The system predicts the binary response (1 = received hormone therapy, 0 = did not)."),
                  
                  h4("Key Inputs"),
                  tags$ul(
                    tags$li("GENOMIC_SCORE alongside 17 core clinical and molecular variables.")
                  )
              )
      )
    )
  )
)

# -------------------------------------------------------------
# 4. Server Logic
# -------------------------------------------------------------
server <- function(input, output, session) {
  current_processed_input <- reactive({
    # Build a 1-row dataset from current UI inputs
    input_row <- prototype
    for (i in seq_along(types)) {
      if (!is.null(input[[f_names[i]]])) {
        if (types[i] %in% c("numeric", "integer")) {
          input_row[1, f_names[i]] <- as.numeric(input[[f_names[i]]])
        } else {
          input_row[1, f_names[i]] <- as.character(input[[f_names[i]]])
          input_row[[f_names[i]]] <- as.factor(input_row[[f_names[i]]])
        }
      }
    }

    if (!is.null(dummy_model)) {
      processed_data <- data.frame(predict(dummy_model, newdata = input_row))
      colnames(processed_data) <- make.names(colnames(processed_data))
      processed_data
    } else {
      input_row
    }
  })

  model_eval <- reactive({
    req(models_list, test_data)
    req(!is.null(test_data$test_x), !is.null(test_data$test_y))
    
    test_x <- test_data$test_x
    test_y <- test_data$test_y
    
    eval_rows <- list()
    roc_objs <- list()
    
    for (model_name in names(models_list)) {
      mod <- models_list[[model_name]]
      pred_class <- predict(mod, newdata = test_x)
      pred_prob <- predict(mod, newdata = test_x, type = "prob")[["Yes"]]
      
      cm <- confusionMatrix(pred_class, test_y, positive = "Yes")
      roc_curve <- roc(response = test_y, predictor = pred_prob, levels = c("No", "Yes"), direction = "<", quiet = TRUE)
      
      eval_rows[[model_name]] <- data.frame(
        Model = model_name,
        Accuracy = as.numeric(cm$overall["Accuracy"]),
        Precision = as.numeric(cm$byClass["Precision"]),
        Recall = as.numeric(cm$byClass["Recall"]),
        F1 = as.numeric(cm$byClass["F1"]),
        ROC_AUC = as.numeric(auc(roc_curve)),
        stringsAsFactors = FALSE
      )
      
      roc_objs[[model_name]] <- roc_curve
    }
    
    list(
      metrics = bind_rows(eval_rows),
      rocs = roc_objs
    )
  })

  local_model_eval <- eventReactive(input$run_pred, {
    req(models_list, test_data)
    req(!is.null(test_data$test_x), !is.null(test_data$test_y))

    test_x <- test_data$test_x
    test_y <- test_data$test_y
    current_x <- current_processed_input()

    common_cols <- intersect(colnames(test_x), colnames(current_x))
    req(length(common_cols) > 0)

    tx_common <- test_x[, common_cols, drop = FALSE]
    cx_common <- current_x[, common_cols, drop = FALSE]

    mu <- suppressWarnings(colMeans(tx_common, na.rm = TRUE))
    sdv <- suppressWarnings(apply(tx_common, 2, sd, na.rm = TRUE))
    sdv[!is.finite(sdv) | sdv == 0] <- 1

    tx_scaled <- sweep(sweep(as.matrix(tx_common), 2, mu, "-"), 2, sdv, "/")
    cx_scaled <- sweep(sweep(as.matrix(cx_common), 2, mu, "-"), 2, sdv, "/")

    dists <- apply(tx_scaled, 1, function(r) {
      sqrt(sum((r - cx_scaled[1, ])^2, na.rm = TRUE))
    })

    n_total <- nrow(test_x)
    k_local <- max(30, floor(0.20 * n_total))
    k_local <- min(k_local, n_total)
    local_idx <- order(dists)[seq_len(k_local)]

    x_local <- test_x[local_idx, , drop = FALSE]
    y_local <- droplevels(test_y[local_idx])

    eval_rows <- list()
    roc_objs <- list()

    for (model_name in names(models_list)) {
      mod <- models_list[[model_name]]
      pred_prob <- predict(mod, newdata = x_local, type = "prob")[["Yes"]]
      pred_class <- factor(ifelse(pred_prob >= 0.5, "Yes", "No"), levels = c("No", "Yes"))

      cm <- confusionMatrix(pred_class, y_local, positive = "Yes")

      auc_val <- NA_real_
      roc_curve <- NULL
      if (length(unique(y_local)) == 2) {
        roc_curve <- roc(response = y_local, predictor = pred_prob, levels = c("No", "Yes"), direction = "<", quiet = TRUE)
        auc_val <- as.numeric(auc(roc_curve))
      }

      eval_rows[[model_name]] <- data.frame(
        Model = model_name,
        Accuracy = as.numeric(cm$overall["Accuracy"]),
        Precision = as.numeric(cm$byClass["Precision"]),
        Recall = as.numeric(cm$byClass["Recall"]),
        F1 = as.numeric(cm$byClass["F1"]),
        ROC_AUC = auc_val,
        Neighborhood_N = k_local,
        stringsAsFactors = FALSE
      )

      roc_objs[[model_name]] <- roc_curve
    }

    list(
      metrics = bind_rows(eval_rows),
      rocs = roc_objs,
      neighborhood_n = k_local
    )
  })

  display_eval <- reactive({
    req(model_eval())
    if (!is.null(input$run_pred) && input$run_pred > 0) {
      return(local_model_eval())
    }
    base <- model_eval()
    base$metrics <- base$metrics %>% mutate(Neighborhood_N = NA_integer_)
    base$neighborhood_n <- NA_integer_
    base
  })

  selected_compare_models <- reactive({
    req(display_eval())
    all_models <- display_eval()$metrics$Model
    chosen <- input$compare_models

    if (is.null(chosen) || length(chosen) == 0) {
      return(character(0))
    }

    intersect(chosen, all_models)
  })

  observeEvent(input$clear_compare, {
    updatePickerInput(session, "compare_models", selected = character(0))
    showNotification("Comparison cleared. Select models again to re-run comparison.", type = "message")
  })
  
  # Reactive block running predictions on button press
  pred_prob <- eventReactive(input$run_pred, {
    req(models_list, input$selected_model)
    
    # Selected Model Object
    mod <- models_list[[input$selected_model]]
    
    processed_data <- current_processed_input()
    
    # Predict probabilities
    prob <- predict(mod, newdata = processed_data, type = "prob")[["Yes"]]
    return(prob)
  })

  patient_compare_probs <- eventReactive(input$run_pred, {
    req(models_list)
    processed_data <- current_processed_input()

    rows <- lapply(names(models_list), function(model_name) {
      mod <- models_list[[model_name]]
      prob <- predict(mod, newdata = processed_data, type = "prob")[["Yes"]]
      data.frame(
        Model = model_name,
        Current_Prediction_Percent = as.numeric(prob) * 100,
        stringsAsFactors = FALSE
      )
    })

    bind_rows(rows)
  })

  recommendation_table <- reactive({
    req(display_eval())

    metrics <- display_eval()$metrics
    if (!is.null(input$run_pred) && input$run_pred > 0) {
      metrics <- metrics %>% left_join(patient_compare_probs(), by = "Model")
    } else {
      metrics <- metrics %>% mutate(Current_Prediction_Percent = NA_real_)
    }

    metrics <- metrics %>%
      mutate(
        Confidence = ifelse(
          is.na(Current_Prediction_Percent),
          0,
          pmax(0, pmin(1, abs(Current_Prediction_Percent / 100 - 0.5) * 2))
        ),
        ROC_AUC_Safe = ifelse(is.na(ROC_AUC), 0, ROC_AUC),
        Score = (0.40 * ROC_AUC_Safe) + (0.30 * F1) + (0.20 * Accuracy) + (0.10 * Confidence)
      ) %>%
      arrange(desc(Score)) %>%
      mutate(Rank = row_number()) %>%
      select(Rank, Model, Score, Accuracy, Precision, Recall, F1, ROC_AUC, Current_Prediction_Percent, Neighborhood_N)

    metrics
  })

  output$recommend_text <- renderText({
    if (is.null(input$run_pred) || input$run_pred == 0) {
      return("Run Prediction to generate a patient-specific model recommendation.")
    }

    rec_tbl <- recommendation_table()
    req(nrow(rec_tbl) > 0)

    best <- rec_tbl[1, , drop = FALSE]
    auc_label <- ifelse(is.na(best$ROC_AUC), "N/A", sprintf("%.3f", best$ROC_AUC))

    paste0(
      "Recommended model: ", best$Model,
      " (Score ", sprintf("%.3f", best$Score),
      ", Local AUC ", auc_label,
      ", F1 ", sprintf("%.3f", best$F1), ")"
    )
  })

  output$recommend_table <- renderDT({
    req(recommendation_table())
    rec_tbl <- recommendation_table() %>% filter(Model %in% selected_compare_models())

    if (nrow(rec_tbl) == 0) {
      return(datatable(
        data.frame(Message = "No models selected. Choose model(s) above to view recommendations."),
        options = list(dom = 't', paging = FALSE),
        rownames = FALSE
      ))
    }

    datatable(rec_tbl,
              options = list(dom = 'tip', pageLength = 10),
              rownames = FALSE) %>%
      formatRound(columns = c("Score", "Accuracy", "Precision", "Recall", "F1", "ROC_AUC"), digits = 4) %>%
      formatRound(columns = c("Current_Prediction_Percent"), digits = 2) %>%
      formatStyle(
        "Rank",
        target = "row",
        backgroundColor = styleEqual(c(1), c("#e8f7ec"))
      )
  })
  
  # Animated Probability Gauge
  output$prob_gauge <- renderPlotly({
    prob_val <- if (is.null(input$run_pred) || input$run_pred == 0) { 0 } else { pred_prob() * 100 }
    
    plot_ly(
w      value = prob_val,
      title = list(text = "Recommendation Probability (%)", font = list(size = 20), x = 0.5),
      type = "indicator",
      mode = "gauge+number",
      number = list(valueformat = ".2f", suffix = "%"),
      gauge = list(
        axis = list(range = list(NULL, 100)),
        bar = list(color = "darkblue"),
        steps = list(
          list(range = c(0, 40), color = "#d4edda"),   # green
          list(range = c(40, 70), color = "#fff3cd"),  # yellow
          list(range = c(70, 100), color = "#f8d7da")  # red
        ),
        threshold = list(
          line = list(color = "black", width = 4),
          thickness = 0.75,
          value = prob_val
        )
      )
    ) %>%
      layout(margin = list(l = 25, r = 25, t = 75, b = 20)) %>%
      config(displayModeBar = FALSE)
  })
  
  # Prediction textual output
  output$pred_text <- renderText({
    if (input$run_pred == 0) return("Awaiting Prediction...")
    paste0("Calculated Probability: ", round(pred_prob() * 100, 2), "%")
  })
  
  # Render Evaluation Table with DT downloadable buttons
  output$eval_table <- renderDT({
    req(display_eval())
    metrics <- display_eval()$metrics %>% filter(Model %in% selected_compare_models())

    if (!is.null(input$run_pred) && input$run_pred > 0) {
      metrics <- metrics %>%
        left_join(patient_compare_probs(), by = "Model")
    } else {
      metrics <- metrics %>% mutate(Current_Prediction_Percent = NA_real_)
    }

    if (nrow(metrics) == 0) {
      return(datatable(
        data.frame(Message = "No models selected. Choose model(s) above to view fresh metrics."),
        options = list(dom = 't', paging = FALSE),
        rownames = FALSE
      ))
    }

    if (!is.null(input$selected_model) && input$selected_model %in% metrics$Model) {
      metrics <- metrics %>%
        mutate(Selected = ifelse(Model == input$selected_model, "Selected", "")) %>%
        arrange(desc(Model == input$selected_model), Model)
    } else {
      metrics <- metrics %>% mutate(Selected = "")
    }
    
    datatable(metrics, 
              extensions = 'Buttons',
              options = list(
                dom = 'Bfrtip',
                buttons = c('copy', 'csv', 'excel')
              ),
              rownames = FALSE) %>%
      formatRound(columns = c("Accuracy", "Precision", "Recall", "F1", "ROC_AUC"), digits = 4) %>%
      formatRound(columns = c("Current_Prediction_Percent"), digits = 2) %>%
      formatRound(columns = c("Neighborhood_N"), digits = 0) %>%
      formatStyle(
        "Selected",
        target = "row",
        backgroundColor = styleEqual(c("Selected", ""), c("#fff6e8", "white"))
      )
  })
  
  # Interactive Bar Chart of Performance Metrics
  output$metrics_bar <- renderPlotly({
    req(display_eval())
    metrics <- display_eval()$metrics %>% filter(Model %in% selected_compare_models())

    if (nrow(metrics) == 0) {
      return(plot_ly() %>% layout(title = "No models selected for comparison"))
    }

    if (!is.null(input$run_pred) && input$run_pred > 0) {
      metrics <- metrics %>%
        left_join(patient_compare_probs(), by = "Model") %>%
        mutate(Current_Pred_Prob = Current_Prediction_Percent / 100)
    }
    
    # Reshape data for grouped bar chart
    plot_data <- tidyr::pivot_longer(
      metrics, 
      cols = if (!is.null(input$run_pred) && input$run_pred > 0) {
        c("Accuracy", "Precision", "Recall", "F1", "ROC_AUC", "Current_Pred_Prob")
      } else {
        c("Accuracy", "Precision", "Recall", "F1", "ROC_AUC")
      },
      names_to = "Metric",
      values_to = "Score"
    )
    
    plot_ly(plot_data, x = ~Metric, y = ~Score, color = ~Model, type = 'bar') %>%
      layout(
        title = if (length(selected_compare_models()) == 1) {
          paste("Evaluation Metrics:", selected_compare_models()[1])
        } else {
          "Evaluation Metrics: Selected Models"
        },
        yaxis = list(title = "Score (0 - 1)", range = c(0, 1)),
        barmode = 'group',
        hovermode = 'compare'
      )
  })
  
  # Recompute ROC curves from active models/test set and update with selected model
  output$roc_curve_out <- renderPlotly({
    req(display_eval())
    rocs <- display_eval()$rocs
    compare_models <- selected_compare_models()
    pred_tbl <- if (!is.null(input$run_pred) && input$run_pred > 0) patient_compare_probs() else NULL

    if (length(compare_models) == 0) {
      return(plot_ly() %>% layout(title = "No models selected for ROC overlay"))
    }
    
    p <- plot_ly(type = "scatter", mode = "lines")
    
    for (model_name in compare_models) {
      roc_obj <- rocs[[model_name]]
      if (is.null(roc_obj)) {
        next
      }

      auc_val <- as.numeric(auc(roc_obj))
      is_selected <- !is.null(input$selected_model) && input$selected_model == model_name
      pred_txt <- ""

      if (!is.null(pred_tbl)) {
        pred_val <- pred_tbl %>% filter(Model == model_name) %>% pull(Current_Prediction_Percent)
        if (length(pred_val) == 1 && is.finite(pred_val)) {
          pred_txt <- paste0(", Pred = ", round(pred_val, 2), "%")
        }
      }
      
      roc_df <- data.frame(
        FPR = 1 - roc_obj$specificities,
        TPR = roc_obj$sensitivities
      )
      
      p <- p %>% add_trace(
        data = roc_df,
        x = ~FPR,
        y = ~TPR,
        name = paste0(model_name, " (AUC = ", round(auc_val, 3), pred_txt, if (is_selected) ", selected" else "", ")"),
        line = list(width = if (is_selected) 4 else 2)
      )
    }
    
    p %>%
      add_segments(
        x = 0, xend = 1, y = 0, yend = 1,
        inherit = FALSE,
        name = "Chance",
        line = list(dash = "dash", color = "gray")
      ) %>%
      layout(
        title = "ROC Curve Overlay",
        xaxis = list(title = "False Positive Rate", range = c(0, 1)),
        yaxis = list(title = "True Positive Rate", range = c(0, 1)),
        hovermode = "closest"
      )
  })
  
}

shinyApp(ui, server)
