# Monte Carlo lab for the transelastic estimator.
# The package's R files are sourced from ./R (copied in by the site build), so the app runs in
# shinylive (webR) without installing the package.
library(shiny)
for (f in sort(list.files("R", pattern = "\\.R$", full.names = TRUE))) source(f, local = FALSE)

fmt <- function(x, d = 4) formatC(x, digits = d, format = "f")
parse_labels <- function(s) { v <- trimws(strsplit(s, "[,;[:space:]]+")[[1]]); v[nzchar(v)] }
sub_lab <- function(z) HTML(sprintf("&alpha;<sub>%s</sub>", z))

ui <- function(request) {
  fluidPage(
    tags$head(tags$script(HTML("Shiny.addCustomMessageHandler('tl_bookmark', function(q) { try { window.parent.postMessage({tl_bookmark: q}, '*'); } catch (e) {} });")),
              tags$style(HTML("
      body { font-family: -apple-system, Helvetica, Arial, sans-serif; }
      .well { background: #f4f7fa; border-color: #d7e0ea; }
      h4 { color: #1b4f72; margin-top: 4px; }
      .note { color: #666; font-size: 0.9em; }
      table.dataTable, .shiny-table { font-size: 0.92em; }
      .alpha-row .form-group { margin-bottom: 6px; }
    "))),
    titlePanel("transelastic: Monte Carlo lab"),
    sidebarLayout(
      sidebarPanel(width = 4,
        h4("Inputs"),
        fluidRow(
          column(8, textInput("labels", "variable inputs (labels, comma-separated)", "L, E, M")),
          column(4, textInput("fixed", "quasi-fixed input", "K"))),
        div(class = "note", "Any number of variable inputs (at least two) with any labels; one quasi-fixed input."),
        h4("Technology (truth)"),
        div(class = "note", "First-order coefficients of the translog at the centre (the quasi-fixed input takes the remainder; constant returns):"),
        uiOutput("alpha_ui"),
        sliderInput("rho_ces", "CES-equivalent curvature (negative: complements)", -0.8, 0.5, -0.3, 0.05),
        checkboxInput("ovr", "override one cross term", TRUE),
        conditionalPanel("input.ovr",
          fluidRow(column(5, uiOutput("ovr_pair_ui")), column(7, sliderInput("a_ovr", "value", -0.05, 0.05, -0.01, 0.005)))),
        h4("Firms and shocks"),
        sliderInput("mu_sd", "dispersion of log(markup - 1)", 0, 0.8, 0.35, 0.05),
        sliderInput("phi_omega", HTML("persistence of productivity &phi;"), 0, 0.95, 0.8, 0.05),
        sliderInput("sd_omega", "s.d. of productivity innovations", 0.02, 0.5, 0.15, 0.01),
        fluidRow(column(5, uiOutput("shock_input_ui")), column(7, sliderInput("sd_w_shock", "dispersion of its price across firms (s.d. of logs)", 0, 2, 1, 0.1))),
        h4("Sample and estimator"),
        sliderInput("N", "firms", 50, 1000, 150, 50),
        sliderInput("Tn", "years", 4, 12, 7, 1),
        sliderInput("n_mc", "Monte Carlo replications", 1, 20, 3, 1),
        uiOutput("norm_ui"),
        checkboxInput("lasso", "lasso on the curvature (BIC)", FALSE),
        actionButton("go", "Run", class = "btn-primary"),
        div(class = "note", style = "margin-top:8px", "Each replication simulates a panel from the technology above, estimates it, and compares the estimates with the truth. A few hundred firms and 3 replications take about a minute in the browser.")
      ),
      mainPanel(width = 8,
        tabsetPanel(
          tabPanel("Results",
            br(), uiOutput("status"),
            h4("Curvature and persistence: truth vs estimates"),
            tableOutput("tab_par"),
            h4("Firm-level elasticities (last replication)"),
            fluidRow(column(6, uiOutput("plot_pair_ui"))),
            fluidRow(column(6, plotOutput("p_rho", height = 300)), column(6, plotOutput("p_mu", height = 300))),
            div(class = "note", "Left: estimated against true price elasticity of the chosen pair (row input's quantity, column input's price), one point per firm-year. Right: estimated against true markup."),
            h4("Replications"),
            tableOutput("tab_reps")),
          tabPanel("The technology",
            br(), h4("Curvature matrix A (variable inputs), as drawn"),
            tableOutput("tab_A"),
            h4("Simulated panel (last replication)"),
            tableOutput("tab_panel"),
            div(class = "note", "Revenue shares and elasticities of the simulated firms, before estimation."))
        )
      )
    )
  )
}

server <- function(input, output, session) {
  # URL bookmarking: the app's inputs are written to its query string on every change, so a link
  # restores the view. Embedded in a page (shinylive iframe) the URL is also sent to the parent page,
  # which mirrors it in its hash (see the page script in montecarlo.qmd).
  observe({
    reactiveValuesToList(input)
    session$doBookmark()
  })
  onBookmarked(function(url) {
    updateQueryString(url)
    session$sendCustomMessage("tl_bookmark", sub("^[^?]*", "", url))
  })

  labs <- reactive({
    v <- parse_labels(input$labels); f <- trimws(input$fixed)
    validate(need(length(v) >= 2, "give at least two variable inputs"), need(nzchar(f) && !(f %in% v), "give a distinct quasi-fixed label"),
             need(!any(grepl("[^A-Za-z0-9]", c(v, f))) && !anyDuplicated(tolower(c(v, f))) && !any(tolower(c(v, f)) == "r"),
                  "labels must be alphanumeric, distinct, and not R"))
    list(v = v, f = f, all = c(v, f))
  })
  pairs_of <- function(v) { pr <- t(utils::combn(length(v), 2)); pname(v[pr[, 1]], v[pr[, 2]], v) }
  default_alpha <- function(v) {
    base <- c(L = 0.30, E = 0.04, M = 0.44)
    a <- ifelse(v %in% names(base), base[v], 0.15); names(a) <- v
    if (sum(a) > 0.9) a <- a / sum(a) * 0.8
    round(a, 2)
  }
  output$alpha_ui <- renderUI({
    v <- labs()$v; a <- default_alpha(v)
    div(class = "alpha-row", style = "display:flex; flex-wrap:wrap; gap:10px",
        lapply(v, function(z) div(style = "flex:0 0 90px", numericInput(paste0("a_", z), sub_lab(z), a[[z]], 0.01, 0.9, 0.01, width = "90px"))))
  })
  output$ovr_pair_ui <- renderUI({ v <- labs()$v; pr <- pairs_of(v); selectInput("ovr_pair", "cross term", pr, selected = pr[1]) })
  output$shock_input_ui <- renderUI({ v <- labs()$v; selectInput("shock_input", "input with dispersed prices", v, selected = if ("E" %in% v) "E" else v[2]) })
  output$norm_ui <- renderUI({ v <- labs()$v; checkboxGroupInput("norm", "normalising equations (stacked)", v, v, inline = TRUE) })
  output$plot_pair_ui <- renderUI({
    v <- labs()$v; all_pairs <- as.vector(t(outer(v, v, function(z, o) pname(z, o, v))))
    selectInput("plot_pair", "elasticity to plot (quantity of, price of)", all_pairs, selected = pname(v[1], v[2], v))
  })

  tech <- reactive({
    lb <- labs(); v <- lb$v
    a <- sapply(v, function(z) { x <- input[[paste0("a_", z)]]; if (is.null(x)) default_alpha(v)[[z]] else x })
    aK <- max(0.05, 1 - sum(a))
    ovr <- if (isTRUE(input$ovr) && !is.null(input$ovr_pair) && input$ovr_pair %in% pairs_of(v)) stats::setNames(list(input$a_ovr), input$ovr_pair) else NULL
    translog_tech_ces(c(a, stats::setNames(aK, lb$f)), rho_ces = input$rho_ces, A_override = ovr)
  })

  output$tab_A <- renderTable({ tl <- tech(); nV <- length(tl$inputs); A <- tl$A[1:nV, 1:nV]; data.frame(input = rownames(A), round(A, 4)) }, digits = 4)

  res <- eventReactive(input$go, {
    tl <- tech(); v <- tl$inputs
    norm <- if (length(input$norm) && all(input$norm %in% v)) input$norm else v
    years <- 2015 + seq_len(input$Tn) - 1
    shock <- if (!is.null(input$shock_input) && input$shock_input %in% v) input$shock_input else v[2]
    sd_fe <- stats::setNames(rep(0.4, length(v) + 1), c(v, tl$fixed)); sd_fe[shock] <- input$sd_w_shock
    sim_args <- list(mu_sd = input$mu_sd, phi_omega = input$phi_omega, sd_omega = input$sd_omega, sd_w_fe = sd_fe)
    pairs <- unique(c(pname(v[1], v[2], v), pname(v[1], v[1], v), if (!is.null(input$plot_pair)) input$plot_pair))
    pairs <- pairs[pairs %in% as.vector(outer(v, v, function(z, o) pname(z, o, v)))]
    withProgress(message = "Simulating and estimating", value = 0, {
      mc <- mc_translog(n_mc = input$n_mc, N = input$N, years = years, tl = tl, norm = norm,
                        lasso = if (isTRUE(input$lasso)) "bic" else "off", pairs = pairs, sim_args = sim_args,
                        progress = function(j) incProgress(1 / input$n_mc, detail = sprintf("replication %d of %d", j, input$n_mc)))
      # keep the last replication's fit for the plots
      p <- do.call(simulate_translog_panel, c(list(N = input$N, years = years, tl = tl, seed = 100 + input$n_mc), sim_args))
      fit <- tryCatch(translog_gmm(p, inputs = v, fixed = tl$fixed, norm = norm, lasso = if (isTRUE(input$lasso)) "bic" else "off"), error = function(e) NULL)
    })
    list(mc = mc, fit = fit, panel = p, norm = norm, tl = tl)
  })

  output$status <- renderUI({
    r <- res(); mc <- r$mc
    if (is.null(mc$estimates)) return(div(class = "alert alert-danger", "All replications failed - try more firms or years."))
    div(class = "note", sprintf("%d replications (%d failed); %d firm-years per panel; inputs %s with %s quasi-fixed; %s equations; lasso %s.",
        nrow(mc$estimates), mc$n_failed, round(mean(mc$estimates$n_obs)), paste(r$tl$inputs, collapse = ", "), r$tl$fixed,
        paste(r$norm, collapse = "+"), if (isTRUE(input$lasso)) "on" else "off"))
  })
  output$tab_par <- renderTable({
    s <- res()$mc$summary; req(s)
    data.frame(parameter = s$parameter, truth = fmt(s$truth), mean = fmt(s$mean), bias = fmt(s$bias), s.d. = fmt(s$sd), RMSE = fmt(s$rmse), check.names = FALSE)
  })
  output$tab_reps <- renderTable({
    r <- res(); e <- r$mc$estimates; req(e)
    curv <- r$fit$layout$curv; if (is.null(curv)) curv <- par_layout(c(r$tl$inputs, r$tl$fixed))$curv
    out <- data.frame(rep = e$rep)
    for (cv in curv) out[[cv]] <- fmt(e[[cv]])
    out$phi <- fmt(e$phi_w, 3)
    for (pr in r$mc$pairs) out[[paste0("cor rho_", pr)]] <- fmt(e[[paste0("cor_rho_", pr)]], 3)
    out$`cor mu` <- fmt(e$cor_mu, 3); out$kept <- e$n_curv; out$J <- fmt(e$J, 1)
    names(out) <- sub("^a_", "a_", names(out)); out
  }, check.names = FALSE)
  output$p_rho <- renderPlot({
    r <- res(); f <- r$fit; req(f); v <- f$inputs
    pr <- if (!is.null(input$plot_pair) && input$plot_pair %in% as.vector(outer(v, v, function(z, o) pname(z, o, v)))) input$plot_pair else pname(v[1], v[2], v)
    d <- f$data; h <- d[[paste0("rho_", pr, "_hat")]]; tr <- d[[paste0("rho_", pr)]]
    ok <- is.finite(h) & is.finite(tr)
    par(mar = c(4, 4, 1, 1))
    plot(tr[ok], h[ok], pch = 16, col = adjustcolor("#1b4f72", 0.4), xlab = paste("true rho_", pr, sep = ""), ylab = paste("estimated rho_", pr, sep = ""))
    abline(0, 1, col = "#c0392b", lwd = 2)
  })
  output$p_mu <- renderPlot({
    f <- res()$fit; req(f)
    d <- f$data; d <- d[is.finite(d$mu_over_gamma_hat), ]
    par(mar = c(4, 4, 1, 1))
    plot(d$mu, d$mu_over_gamma_hat, pch = 16, col = adjustcolor("#1b4f72", 0.4), xlab = "true markup", ylab = "estimated markup / gamma")
    abline(0, 1, col = "#c0392b", lwd = 2)
  })
  output$tab_panel <- renderTable({
    r <- res(); p <- r$panel; req(p); v <- r$tl$inputs
    q <- function(x) stats::quantile(x, c(.1, .5, .9), na.rm = TRUE)
    vars <- c(stats::setNames(paste0("S", v), paste(v, "share")), markup = "mu",
              stats::setNames(paste0("rho_", pname(v, v, v)), paste0("rho_", pname(v, v, v))),
              stats::setNames(paste0("rho_", pname(v[1], v[2], v)), paste0("rho_", pname(v[1], v[2], v))))
    Q <- sapply(vars, function(cn) q(p[[cn]]))
    data.frame(variable = names(vars), p10 = fmt(Q[1, ], 3), median = fmt(Q[2, ], 3), p90 = fmt(Q[3, ], 3))
  })
}

shinyApp(ui, server, enableBookmarking = "url")
