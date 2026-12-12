# The association tabs' module servers must start. dedupe_reactive() evaluates its
# reactive when it is built, so a reactive that reads one defined further down the
# server function stops the whole module at start-up ("could not find function"),
# and the tab renders nothing; no test built these servers, so b1b920c shipped
# exactly that (finding 09e392, fixed in 12e9c47). A project with no outputs is
# enough: every loader returns empty and nothing else is needed to start.

test_that("the GEA and GWAS module servers start on a project with no outputs", {
    # Projects stay in the suite's temp root; the code root is the real repository,
    # whose workflow/methods/*.py the method registries read (the temp root has none).
    withr::local_options(
        clinego.project_root  = CLINEGO_TEST_ROOT,
        clinego.pipeline_path = normalizePath(test_path("..", "..", "..", "..")))
    a <- paste0("start_", as.integer(Sys.time()))
    withr::defer(unlink(project_base(a), recursive = TRUE))
    dir.create(project_base(a), recursive = TRUE, showWarnings = FALSE)
    pd <- shiny::reactiveVal(list(name = a, config = list(), k_best = 3L))
    # plotly warns when event_data() is asked for a source no plot has registered
    # yet, which is every overlay of a server that has drawn nothing; the live app
    # logs the same notice at start-up. Only that notice is muffled.
    start <- function(server) withCallingHandlers(
        shiny::testServer(server, args = list(project_data = pd), session$flushReact()),
        warning = function(w) {
            if (grepl("event tied a source ID of .* is not registered", conditionMessage(w)))
                invokeRestart("muffleWarning")
        })
    expect_no_error(start(mod_gea_server))
    expect_no_error(start(mod_gwas_server))
})
