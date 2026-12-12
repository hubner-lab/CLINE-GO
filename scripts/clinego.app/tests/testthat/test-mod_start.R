# The association tabs' module servers must start. dedupe_reactive() evaluates its
# reactive when it is built, so a reactive that reads one defined further down the
# server function stops the whole module at start-up ("could not find function"),
# and the tab renders nothing; no test built these servers, so b1b920c shipped
# exactly that (finding 09e392, fixed in 12e9c47). A project with no outputs is
# enough: every loader returns empty and nothing else is needed to start.

test_that("the GEA and GWAS module servers start on a project with no outputs", {
    a <- paste0("start_", as.integer(Sys.time()))
    withr::defer(unlink(project_base(a), recursive = TRUE))
    dir.create(project_base(a), recursive = TRUE, showWarnings = FALSE)
    pd <- shiny::reactiveVal(list(name = a, config = list(), k_best = 3L))
    expect_no_error(shiny::testServer(mod_gea_server, args = list(project_data = pd), {
        session$flushReact()
    }))
    expect_no_error(shiny::testServer(mod_gwas_server, args = list(project_data = pd), {
        session$flushReact()
    }))
})
