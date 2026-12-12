library(qs)
library(ggplot2)
library(gradientForest)
library(stringr)
library(svglite)
source("/pipeline/scripts/R/utils/theme_clinego.R")
args = commandArgs(trailingOnly=TRUE)
###############
GF_ADAPTIVE_PATH = args[1]
GF_RANDOM_PATH = args[2]    # path or "NULL"
PREDICTORS_SELECTED = args[3] %>% str_split(',') %>% unlist
OUT_PNG = args[4]
INTER_DIR = args[5]
###############

# Derive SVG and QS paths from PNG path
OUT_SVG <- sub("\\.png$", ".svg", OUT_PNG)
OUT_QS  <- file.path(INTER_DIR, sub("\\.png$", ".qs", basename(OUT_PNG)))

message('INFO: Plotting Cumulative Importance')

gf <- qread(GF_ADAPTIVE_PATH)
has_random <- GF_RANDOM_PATH != 'NULL'
if (has_random) {
  gf_random <- qread(GF_RANDOM_PATH)
  # A list sentinel (status empty_forest) means no random SNP had a positive R^2 — there is
  # no neutral curve to draw; the adaptive curves are plotted alone.
  if (!inherits(gf_random, 'gradientForest')) {
    message('INFO: random model is a sentinel (', gf_random$status, '): ', gf_random$reason, ' — neutral curves omitted')
    has_random <- FALSE
  }
}

# A model fitted on another predictor set (left in a copied tree after a
# Maladaptation.predictors change) failed inside cumimp() with "Predictor bio_4 does not
# belong to gradientForest object" (178ead). Name the model and both sets instead.
check_model_predictors <- function(model, path) {
  fitted <- grep('^MEM[0-9]+$', names(model$X), value = TRUE, invert = TRUE)  # dbMEM excluded
  if (!setequal(fitted, PREDICTORS_SELECTED))
    stop('FATAL: ', path, ' was fitted on ', paste(sort(fitted), collapse = ','),
         ', not on Maladaptation.predictors (', paste(PREDICTORS_SELECTED, collapse = ','),
         '): refit it (rule gradient_forest_adaptive or gradient_forest_random)')
}
check_model_predictors(gf, GF_ADAPTIVE_PATH)
if (has_random) check_model_predictors(gf_random, GF_RANDOM_PATH)

curve_rows <- function(model, bio, label) {
  ci <- cumimp(model, predictor = bio, type = "Overall")
  data.frame(predictor = rep(bio, length(ci$x)), x = ci$x, y = ci$y, Model = rep(label, length(ci$x)))
}
curves <- do.call(rbind, lapply(PREDICTORS_SELECTED, function(bio) {
  df <- curve_rows(gf, bio, 'Adaptive')
  if (has_random) df <- rbind(df, curve_rows(gf_random, bio, 'Neutral'))
  df
}))
curves$predictor <- factor(curves$predictor, levels = PREDICTORS_SELECTED)

# One panel per predictor in the config's order, one shared y title and legend, the canvas
# sized by the panel count: separate ggarrange()d plots on a fixed 7 x 7 in canvas overprinted
# each other's y titles and crammed the x ticks at 10 predictors (f2d8c6). Colours from
# theme_clinego: the adaptive curve in the significance red (its SNPs are the candidate set),
# the neutral one in the no-flag green.
n <- length(PREDICTORS_SELECTED)
ncols <- min(n, 3)
nrows <- ceiling(n / ncols)

gCumImp <- ggplot(curves, aes(x = x, y = y, color = Model)) +
  geom_line() +
  facet_wrap(~ predictor, ncol = ncols, scales = 'free', drop = FALSE) +
  scale_x_continuous(breaks = scales::breaks_extended(n = 4),
                     guide = guide_axis(check.overlap = TRUE)) +
  scale_color_manual(values = c('Adaptive' = CLINEGO_SIGNIFICANCE, 'Neutral' = CLINEGO_NEUTRAL),
                     name = NULL) +
  labs(x = 'Predictor value', y = 'Cumulative importance') +
  theme_clinego_grid()

plot_w <- 1 + 2.6 * ncols
plot_h <- 1.2 + 2.2 * nrows
ggsave(OUT_PNG, gCumImp, width = plot_w, height = plot_h, dpi = 300)
ggsave(OUT_SVG, gCumImp, width = plot_w, height = plot_h,
       device = svglite::svglite, bg = "transparent", fix_text_size = FALSE)
qsave(gCumImp, OUT_QS)

message('INFO: Cumulative importance plot complete')
