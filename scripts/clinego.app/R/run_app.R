#' Run the CLINE-GO results viewer
#'
#' @param pipeline_path path to the pipeline root (default: /pipeline)
#' @param ... additional arguments passed to shiny::shinyApp() options
#' @export
run_app <- function(pipeline_path = NULL, ...) {
    if (!is.null(pipeline_path)) {
        options(clinego.pipeline_path = pipeline_path)
    }
    # bslib's compiled-Sass cache goes to <app dir>/app_cache/sass when sass sees a
    # hosted app, and under `clinego app` the app runs in the user's mounted project
    # folder, which then kept an app_cache/ (400450). A folder in tempdir() keeps the
    # cache for the session and out of the project. An explicit sass.cache wins.
    if (is.null(getOption("sass.cache"))) {
        options(sass.cache = file.path(tempdir(), "sass-cache"))
    }

    shiny::shinyApp(
        ui     = app_ui,
        server = app_server,
        options = list(...)
    )
}
