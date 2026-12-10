# Monte Carlo lab for the transelastic estimator.
# The package's R files are sourced from ./R (copied in by the site build), so the app runs in
# shinylive (webR) without installing the package.
library(shiny)
for (f in sort(list.files("R", pattern = "\\.R$", full.names = TRUE))) source(f, local = FALSE)

fmt <- function(x, d = 4) formatC(x, digits = d, format = "f")

ui <- function(request) {
  fluidPage(
    tags$head(tags$script(HTML("Shiny.addCustomMessageHandler('tl_bookmark', function(q) { try { window.parent.postMessage({tl_bookmark: q}, '*'); } catch (e) {} });")),
              tags$style(HTML("
      body { font-family: -apple-system, Helvetica, Arial, sans-serif; }
      .well { background: #f4f7fa; border-color: #d7e0ea; }
      h4 { color: #1b4f72; margin-top: 4px; }
      .note { color: #666; font-size: 0.9em; }
      table.dataTable, .shiny-table { font-size: 0.92em; }
    "))),
    titlePanel("transelastic: Monte Carlo lab"),
    sidebarLayout(
      sidebarPanel(width = 4,
        h4("Technology (truth)"),
        div(class = "note", "First-order coefficients of the translog at the centre (capital takes the remainder; constant returns):"),
        fluidRow(
          column(4, numericInput("aL", HTML("&alpha;<sub>L</sub>"), 0.30, 0.05, 0.8, 0.01)),
          column(4, numericInput("aE", HTML("&alpha;<sub>E</sub>"), 0.04, 0.01, 0.4, 0.01)),
          column(4, numericInput("aM", HTML("&alpha;<sub>M</sub>"), 0.44, 0.05, 0.8, 0.01))),
        sliderInput("rho_ces", "CES-equivalent curvature (negative: complements)", -0.8, 0.5, -0.3, 0.05),
        checkboxInput("ovr", HTML("override &alpha;<sub>LE</sub>"), TRUE),
        conditionalPanel("input.ovr", sliderInput("aLE", HTML("&alpha;<sub>LE</sub>"), -0.05, 0.05, -0.01, 0.005)),
        h4("Firms and shocks"),
        sliderInput("mu_sd", "dispersion of log(markup - 1)", 0, 0.8, 0.35, 0.05),
        sliderInput("phi_omega", HTML("persistence of productivity &phi;"), 0, 0.95, 0.8, 0.05),
        sliderInput("sd_omega", "s.d. of productivity innovations", 0.02, 0.5, 0.15, 0.01),
        sliderInput("sd_wE", "dispersion of firms' energy prices (s.d. of logs)", 0, 2, 1, 0.1),
        h4("Sample and estimator"),
        sliderInput("N", "firms", 50, 1000, 150, 50),
        sliderInput("Tn", "years", 4, 12, 7, 1),
        sliderInput("n_mc", "Monte Carlo replications", 1, 20, 3, 1),
        checkboxGroupInput("norm", "normalising equations (stacked)", c("E", "M", "L"), c("E", "M", "L"), inline = TRUE),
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
            fluidRow(column(6, plotOutput("p_rhoLE", height = 300)), column(6, plotOutput("p_mu", height = 300))),
            div(class = "note", "Left: estimated against true labour-energy cross-price elasticity, one point per firm-year. Right: estimated against true markup."),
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

  tech <- reactive({
    a <- c(L = input$aL, E = input$aE, M = input$aM)
    aK <- max(0.05, 1 - sum(a))
    ovr <- if (isTRUE(input$ovr)) list(LE = input$aLE) else NULL
    translog_tech_ces(c(a, K = aK), rho_ces = input$rho_ces, A_override = ovr)
  })

  output$tab_A <- renderTable({ A <- tech()$A[1:3, 1:3]; data.frame(input = rownames(A), round(A, 4)) }, digits = 4)

  res <- eventReactive(input$go, {
    tl <- tech()
    norm <- if (length(input$norm)) input$norm else "E"
    years <- 2015 + seq_len(input$Tn) - 1
    withProgress(message = "Simulating and estimating", value = 0, {
      mc <- mc_translog(n_mc = input$n_mc, N = input$N, years = years, tl = tl, norm = norm,
                        lasso = if (isTRUE(input$lasso)) "bic" else "off",
                        sim_args = list(mu_sd = input$mu_sd, phi_omega = input$phi_omega, sd_omega = input$sd_omega,
                                        sd_w_fe = c(L = 0.4, E = input$sd_wE, M = 0.4, K = 0.4)),
                        progress = function(j) incProgress(1 / input$n_mc, detail = sprintf("replication %d of %d", j, input$n_mc)))
      # keep the last replication's fit for the plots
      p <- do.call(simulate_translog_panel, c(list(N = input$N, years = years, tl = tl, seed = 100 + input$n_mc),
                                              list(mu_sd = input$mu_sd, phi_omega = input$phi_omega, sd_omega = input$sd_omega,
                                                   sd_w_fe = c(L = 0.4, E = input$sd_wE, M = 0.4, K = 0.4))))
      fit <- tryCatch(translog_gmm(p, norm = norm, lasso = if (isTRUE(input$lasso)) "bic" else "off"), error = function(e) NULL)
    })
    list(mc = mc, fit = fit, panel = p)
  })

  output$status <- renderUI({
    r <- res(); mc <- r$mc
    if (is.null(mc$estimates)) return(div(class = "alert alert-danger", "All replications failed - try more firms or years."))
    div(class = "note", sprintf("%d replications (%d failed); %d firm-years per panel; %s equations; lasso %s.",
        nrow(mc$estimates), mc$n_failed, round(mean(mc$estimates$n_obs)), paste(if (length(input$norm)) input$norm else "E", collapse = "+"),
        if (isTRUE(input$lasso)) "on" else "off"))
  })
  output$tab_par <- renderTable({
    s <- res()$mc$summary; req(s)
    data.frame(parameter = s$parameter, truth = fmt(s$truth), mean = fmt(s$mean), bias = fmt(s$bias), s.d. = fmt(s$sd), RMSE = fmt(s$rmse), check.names = FALSE)
  })
  output$tab_reps <- renderTable({
    e <- res()$mc$estimates; req(e)
    data.frame(rep = e$rep, a_LL = fmt(e$a_LL), a_LE = fmt(e$a_LE), a_EE = fmt(e$a_EE), a_LM = fmt(e$a_LM), a_EM = fmt(e$a_EM), a_MM = fmt(e$a_MM),
               phi = fmt(e$phi_w, 3), `cor rho_LE` = fmt(e$cor_rho_LE, 3), `cor mu` = fmt(e$cor_mu, 3), kept = e$n_curv, J = fmt(e$J, 1), check.names = FALSE)
  })
  output$p_rhoLE <- renderPlot({
    f <- res()$fit; req(f)
    d <- f$data; d <- d[is.finite(d$rho_LE_hat), ]
    par(mar = c(4, 4, 1, 1))
    plot(d$rho_LE, d$rho_LE_hat, pch = 16, col = adjustcolor("#1b4f72", 0.4), xlab = "true rho_LE", ylab = "estimated rho_LE")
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
    p <- res()$panel; req(p)
    q <- function(x) stats::quantile(x, c(.1, .5, .9))
    data.frame(variable = c("labour share", "energy share", "materials share", "markup", "rho_LL", "rho_LE"),
               p10 = fmt(c(q(p$SL)[1], q(p$SE)[1], q(p$SM)[1], q(p$mu)[1], q(p$rho_LL)[1], q(p$rho_LE)[1]), 3),
               median = fmt(c(q(p$SL)[2], q(p$SE)[2], q(p$SM)[2], q(p$mu)[2], q(p$rho_LL)[2], q(p$rho_LE)[2]), 3),
               p90 = fmt(c(q(p$SL)[3], q(p$SE)[3], q(p$SM)[3], q(p$mu)[3], q(p$rho_LL)[3], q(p$rho_LE)[3]), 3))
  })
}

shinyApp(ui, server, enableBookmarking = "url")
