# Combine three independently reconstructed trials and three existing PNGs.
# Existing B/D/F are read only. No emulation analysis or fitting.
library(cowplot); library(magick); library(png); library(ggplot2)
OUT <- if(isTRUE(getOption("km.redigitized", FALSE))) "results/redigitized" else "results"
left <- file.path(OUT,c("checkmate_trial.png","flaura_trial.png","keynote_trial.png"))
right <- file.path("..", "Inputs", c("CheckMate", "FLAURA", "KEYNOTE"),
                   c("survival_plot_edb1.png", "survival_plot_truncate_edb1.png",
                     "survival_plot_edb1.png"))
stopifnot(all(file.exists(c(left,right))))
# Match 10:6 geometry before alignment. Retain the December KEYNOTE colors.
normalise <- function(f) {
  im <- image_read(f)
  info <- image_info(im)
  if(abs(info$width/info$height - 10/6)>.002) stop("Unexpected panel aspect ratio: ",f)
  if(info$width!=3000 || info$height!=1800) im <- image_resize(im, "3000x1800!")
  image_background(im, "white", flatten=TRUE)
}
imgs  <- c(left[1], right[1], left[2], right[2], left[3], right[3])   # row-major: a,b / c,d / e,f

detect_axis <- function(f) {
  im <- readPNG(image_write(normalise(f),format="png"))
  g  <- if (length(dim(im)) == 3) (im[,,1] + im[,,2] + im[,,3]) / 3 else im
  h <- nrow(g); w <- ncol(g)
  rows <- round(0.25 * h):round(0.55 * h)            # curve mid-band
  cc   <- colSums(g[rows, ] < 0.5)
  cand <- which(cc > 0.6 * length(rows))
  cand <- cand[cand > 0.04 * w & cand < 0.5 * w]
  if (length(cand)) min(cand) else NA_integer_
}

ax  <- vapply(imgs, detect_axis, integer(1))
if (anyNA(ax)) stop("Axis not detected: ",paste(imgs[is.na(ax)],collapse=", "))
W0  <- 3000                                          # all inputs are 3000 wide
tgt <- max(ax)                                       # common y-axis x (rightmost)
Lpad <- tgt - ax                                     # white to add on the left of each
Wfin <- W0 + max(Lpad)                               # common final canvas width
cat("axis x:", paste(ax, collapse = " "), "-> aligned to", tgt, "| canvas", Wfin, "x1800\n")

align_img <- function(f, lpad) {
  im <- normalise(f)
  im <- image_extent(im, sprintf("%dx1800", W0 + lpad), gravity = "east",  color = "white") # pad left
  im <- image_extent(im, sprintf("%dx1800", Wfin),      gravity = "west",  color = "white") # pad right
  im
}
panels <- Map(function(f, lp) ggdraw() + draw_image(align_img(f, lp)), imgs, Lpad)

p <- plot_grid(plotlist = panels, ncol = 2,
               labels = "AUTO", label_size = 16, label_fontface = "bold")  # JAMA: uppercase A-F
# match output aspect to the aligned panel size so draw_image does not re-center
ggsave(file.path(OUT, "Figure_3_combined_3x2.png"), p,
       width = 16, height = 16 * (3 * 1800) / (2 * Wfin), dpi = 300)
cat("wrote Figure_3_combined_3x2.png\n")

