###############################################################################
# ASPRS GeoChallenge 2026 - Automated wildfire burn perimeter mapping
# Pine Gulch Fire, Colorado (2020)
#
# Method (one workflow, applied unchanged to every fire):
#   Step 1  Load pre- and post-fire Sentinel-2 images
#   Step 2  Compute burn indices and mask water
#   Step 3  Set an automatic burn threshold from the scene (Otsu)
#   Step 4  Group pixels by spectral change (k-means, 7 groups)
#   Step 5  Label the burned groups
#   Step 6  Keep only regions that contain confident burn (seed pixels)
#   Step 7  Clean and convert to polygons      -> detected burn area
#   Step 8  Fill gaps enclosed by burned area   -> final fire perimeter
#   Step 9  Accuracy assessment against the reference perimeter
#   Step 10 Figures (gaps, dNBR, Step 7 vs Step 8, missed/extra)
#
# Inputs : <SITE>_S2_pre.tif, <SITE>_S2_post.tif (12-band Sentinel-2 L2A
#          composites exported from Google Earth Engine; 20 m; values x10000)
# Package: terra only
###############################################################################
library(terra)

# ================= SITE SETTINGS =================
SITE      <- "pinegulch"
FIRE_NAME <- "Pine Gulch Fire, CO"
IMG_DIR   <- "C:/Users/User12345/OneDrive/OneDrive - Florida International University/GeoChallengeWebsite/GeoChallenge_pinegulch"
REF_FILE  <- "C:/Users/User12345/OneDrive/OneDrive - Florida International University/GeoChallengeWebsite/bsp_rmwgbd61ef8hugzoosou/mtbs/2020/mtbs_co3933610852620200731_10021021/mtbs_co3933610852620200731_10021021_20190818_20210812_burn_area.shp"
# REF_FILE <- NULL if no reference perimeter
REF_LABEL <- "Reference (MTBS)"

# ================= METHOD SETTINGS (identical for every fire) =================
N_GROUPS   <- 7       # Step 4: number of k-means groups (tested 4-7 on two fires)
SEED_PCTL  <- 0.75    # Step 6: seeds = most severe quarter of burned-group pixels
OPEN_PX    <- 1       # Step 7: opening radius, pixels (removes speckle)
CLOSE_PX   <- 3       # Step 7: closing radius, pixels (closes narrow gaps)
MIN_HA     <- 10      # Step 7: smallest polygon kept, hectares
THR_MIN    <- 0.10    # Step 3: limits for the automatic threshold
THR_MAX    <- 0.35
N_SAMPLE   <- 50000   # Step 4: pixels used to fit k-means
RAND_SEED  <- 42      # Step 4: makes k-means repeatable
FIG_CEX    <- 0.8     # Step 10: text size in figures (1 = default; smaller = smaller text)

# ================= HELPER FUNCTIONS =================
resolve_path <- function(path, what) {
  if (file.exists(path)) return(path)
  alt <- sub("/OneDrive/OneDrive - ", "/OneDrive - ", path, fixed = TRUE)
  if (file.exists(alt)) return(alt)
  message("Not found: ", path, "\nPlease select ", what, " in the dialog.")
  file.choose()
}

nd <- function(r, a, b) (r[[a]] - r[[b]]) / (r[[a]] + r[[b]])

otsu <- function(x, bins = 256) {
  x <- x[is.finite(x)]
  q <- quantile(x, c(0.001, 0.999)); x <- x[x >= q[1] & x <= q[2]]
  h <- hist(x, breaks = bins, plot = FALSE)
  p <- h$counts / sum(h$counts); m <- h$mids
  w0 <- cumsum(p); mu <- cumsum(p * m); muT <- mu[length(mu)]
  m[which.max((muT * w0 - mu)^2 / (w0 * (1 - w0)))]
}

clean <- function(b) {
  b <- ifel(is.na(b), 0, b)
  k <- function(n) matrix(1, 2 * n + 1, 2 * n + 1)
  b <- focal(b, k(OPEN_PX),  "min", na.rm = TRUE)
  b <- focal(b, k(OPEN_PX),  "max", na.rm = TRUE)
  b <- focal(b, k(CLOSE_PX), "max", na.rm = TRUE)
  focal(b, k(CLOSE_PX), "min", na.rm = TRUE)
}

to_polygons <- function(bin, seed) {
  p  <- patches(bin, directions = 8, zeroAsNA = TRUE)
  fq <- freq(p)
  keep <- fq$value[fq$count * cell_ha >= MIN_HA]
  z <- zonal(seed, p, "max", na.rm = TRUE)
  keep <- intersect(keep, z[[1]][z[[2]] == 1])
  if (length(keep) == 0) stop("No burned region left")
  s <- disagg(as.polygons(ifel(p %in% keep, 1, NA), dissolve = TRUE))
  s <- simplifyGeom(s, tolerance = 1.5 * res(bin)[1])
  s$ha <- expanse(s, unit = "ha")
  s
}

save_vector <- function(p, label) {
  writeVector(p, file.path(OUT_DIR, paste0(SITE, "_", label, ".shp")), overwrite = TRUE)
}

validate <- function(perim) {
  pr <- rasterize(perim, dnbr, field = 1, background = 0)
  ha <- function(x) global(x, "sum", na.rm = TRUE)[1, 1] * cell_ha
  out <- c(mapped_ha = ha(pr), reference_ha = ha(ref),
           correct_ha = ha(pr & ref), union_ha = ha(pr | ref),
           extra_ha = ha(pr & !ref), missed_ha = ha(ref & !pr))
  out["precision"] <- out["correct_ha"] / out["mapped_ha"]
  out["recall"]    <- out["correct_ha"] / out["reference_ha"]
  out["IoU"]       <- out["correct_ha"] / out["union_ha"]
  out
}

save_png <- function(fun, name, w = 2400, h = 1200) {
  fun()
  png(file.path(OUT_DIR, paste0(SITE, "_", name, ".png")), width = w, height = h, res = 200, pointsize = 10)
  fun(); invisible(dev.off())
}

# ================= STEP 1. LOAD IMAGES =================
pre_file  <- resolve_path(file.path(IMG_DIR, paste0(SITE, "_S2_pre.tif")),  "the PRE-fire image (.tif)")
IMG_DIR   <- dirname(pre_file)
post_file <- resolve_path(file.path(IMG_DIR, paste0(SITE, "_S2_post.tif")), "the POST-fire image (.tif)")
if (!is.null(REF_FILE)) REF_FILE <- resolve_path(REF_FILE, "the reference perimeter (.shp)")
OUT_DIR <- file.path(IMG_DIR, "outputs")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

bands <- c("B1","B2","B3","B4","B5","B6","B7","B8","B8A","B9","B11","B12")
load_s2 <- function(f) {
  r <- rast(f)
  if (nlyr(r) != length(bands)) stop("Expected 12 bands in ", basename(f))
  names(r) <- bands
  nodata <- (r[["B8A"]] == 0) & (r[["B12"]] == 0)    # exported gaps are 0
  mask(r, nodata, maskvalues = 1) / 10000            # reflectance 0-1
}
pre  <- load_s2(pre_file)
post <- load_s2(post_file)
compareGeom(pre, post)
cell_ha <- prod(res(pre)) / 1e4

# ================= STEP 2. BURN INDICES AND WATER MASK =================
nbr_pre  <- nd(pre,  "B8A", "B12")
nbr_post <- nd(post, "B8A", "B12")
dnbr     <- nbr_pre - nbr_post;                       names(dnbr) <- "dNBR"
dndvi    <- nd(pre, "B8", "B4")   - nd(post, "B8", "B4")
dnbr2    <- nd(pre, "B11", "B12") - nd(post, "B11", "B12")
dswir    <- post[["B12"]] - pre[["B12"]]

water    <- (nd(pre, "B3", "B11") > 0) | (nd(post, "B3", "B11") > 0)   # MNDWI > 0
burnable <- !water
d <- mask(dnbr, burnable, maskvalues = 0)

# ================= STEP 3. AUTOMATIC BURN THRESHOLD =================
thr <- min(max(otsu(values(d, na.rm = TRUE)), THR_MIN), THR_MAX)
cat("Step 3 - burn threshold (dNBR):", round(thr, 3), "\n")

# ================= STEP 4. GROUP PIXELS BY SPECTRAL CHANGE =================
feat <- c(dnbr, dndvi, dnbr2, dswir, nbr_post, post[["B8A"]])
names(feat) <- c("dNBR", "dNDVI", "dNBR2", "dSWIR", "NBR_post", "NIR_post")
feat <- mask(feat, burnable, maskvalues = 0)
X  <- values(feat)
ok <- which(complete.cases(X))

set.seed(RAND_SEED)
idx <- sample(ok, min(N_SAMPLE, length(ok)))
mu  <- colMeans(X[idx, ]); sdv <- apply(X[idx, ], 2, sd)
km  <- kmeans(scale(X[idx, ], mu, sdv), centers = N_GROUPS, nstart = 10, iter.max = 100)

Xs   <- sweep(sweep(X[ok, ], 2, mu), 2, sdv, "/")
best <- rep(Inf, length(ok)); grp <- integer(length(ok))
for (k in seq_len(N_GROUPS)) {
  dk <- rowSums(sweep(Xs, 2, km$centers[k, ])^2)
  u <- dk < best; grp[u] <- k; best[u] <- dk[u]
}
dn_ok <- X[ok, "dNBR"]
rm(X, Xs, best); gc()

v <- rep(NA_integer_, ncell(dnbr)); v[ok] <- grp
groups <- mask(focal(setValues(rast(dnbr), v), 3, "modal", na.rm = TRUE), burnable, maskvalues = 0)

# ================= STEP 5. LABEL THE BURNED GROUPS =================
gm <- tapply(dn_ok, grp, mean)
cat("Step 5 - mean dNBR per group:\n"); print(round(gm, 3))
burned_ids <- as.integer(names(gm)[gm > thr])
if (length(burned_ids) == 0) stop("No group passed the burn threshold")
cat("Step 5 - groups labelled burned:", burned_ids, "\n")
burned_px <- groups %in% burned_ids

# ================= STEP 6. CONFIDENT BURN (SEED PIXELS) =================
seed_thr <- quantile(dn_ok[grp %in% burned_ids], SEED_PCTL)
cat("Step 6 - seed threshold (dNBR):", round(seed_thr, 3), "\n")
seeds <- (dnbr > seed_thr) & burned_px

# ================= STEP 7. DETECTED BURN AREA =================
burn_detected <- to_polygons(clean(burned_px), seeds)
save_vector(burn_detected, "burn_detected")
cat("Step 7 - detected burn area (ha):", round(sum(burn_detected$ha)), "\n")

# ================= STEP 8. FINAL FIRE PERIMETER =================
burn_perimeter <- fillHoles(burn_detected)
burn_perimeter$ha <- expanse(burn_perimeter, unit = "ha")
save_vector(burn_perimeter, "burn_perimeter")
cat("Step 8 - final perimeter area (ha):", round(sum(burn_perimeter$ha)), "\n")

# ================= STEP 9. ACCURACY ASSESSMENT =================
if (!is.null(REF_FILE)) {
  ref_v <- project(vect(REF_FILE), crs(dnbr))
  ref   <- rasterize(ref_v, dnbr, field = 1, background = 0)
  
  acc <- rbind("Step 7 - detected burn area"  = validate(burn_detected),
               "Step 8 - final fire perimeter" = validate(burn_perimeter))
  print(round(acc, 3))
  write.csv(round(acc, 4), file.path(OUT_DIR, paste0(SITE, "_accuracy.csv")))
  
  gap_ha <- global(is.na(dnbr) & ref == 1, "sum")[1, 1] * cell_ha
  cat("Reference area with no image data (ha):", round(gap_ha), "\n")
}

# ================= STEP 10. FIGURES =================
# Figure sequence (same order as the exploratory script):
#   Fig 1  Data gaps in the pre- and post-fire images
#   Fig 2  dNBR with the detected burn, final perimeter and reference
#   Fig 3  Detected burn (Step 7) | final perimeter (Step 8) | what Step 8 added
#   Fig 4  Where the final perimeter misses or exceeds the reference
has_ref <- !is.null(REF_FILE)
add_ref <- function(col = "black", lwd = 1.2) if (has_ref) plot(ref_v, add = TRUE, border = col, lwd = lwd)

# Legend in a strip along the bottom of the whole figure (never clipped)
add_bottom_legend <- function(...) {
  op <- par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
  plot(0, 0, type = "n", bty = "n", xaxt = "n", yaxt = "n")
  legend("bottom", horiz = TRUE, bty = "n", cex = 1.1, ...)
  par(op)
}

# ---- Figure 1: data gaps in the pre- and post-fire images ----
plot_gaps <- function() {
  op <- par(mfrow = c(1, 2), mar = c(1, 1, 4, 1), cex = FIG_CEX)
  for (nm in c("Pre-fire", "Post-fire")) {
    img <- if (nm == "Pre-fire") pre else post
    gap <- as.int(is.na(img[["B8A"]]))
    coltab(gap) <- data.frame(value = 0:1, col = c("#B7E4A7", "#D62728"))
    n_gap <- global(gap, "sum", na.rm = TRUE)[1, 1]
    plot(gap, legend = FALSE, axes = FALSE, mar = c(1, 1, 4, 1),
         main = sprintf("%s image\n%s gap cells (%.1f ha)", nm,
                        format(n_gap, big.mark = ","), n_gap * cell_ha))
    add_ref()
  }
  par(op)
  add_bottom_legend(fill = c("#B7E4A7", "#D62728"),
                    legend = c("Valid data", "Gap (no clear observation)"))
}
save_png(plot_gaps, "fig1_data_gaps", w = 2800, h = 1400)

# ---- Figure 2: dNBR with the detected burn, final perimeter and reference ----
plot_dnbr <- function() {
  op <- par(cex = FIG_CEX); on.exit(par(op))
  plot(dnbr, range = c(-0.1, 0.7), axes = FALSE, mar = c(1, 1, 4, 4),
       main = sprintf("%s - dNBR with mapped perimeters\nburn threshold %.3f (Step 3)",
                      FIRE_NAME, thr))
  plot(burn_detected,  add = TRUE, border = "yellow", lwd = 1.5)
  plot(burn_perimeter, add = TRUE, border = "cyan",   lwd = 1.5)
  add_ref("red", 1.5)
  add_bottom_legend(lwd = 2, col = c("yellow", "cyan", if (has_ref) "red"),
                    legend = c("Detected burn (Step 7)", "Final perimeter (Step 8)",
                               if (has_ref) REF_LABEL))
}
save_png(plot_dnbr, "fig2_dnbr_perimeters", w = 1800, h = 1600)

# ---- Figure 3: detected burn | final perimeter | what Step 8 added ----
r_det <- rasterize(burn_detected,  dnbr, field = 1, background = 0)
r_fin <- rasterize(burn_perimeter, dnbr, field = 1, background = 0)
title_acc <- function(lbl, row) {
  if (!has_ref) return(lbl)
  sprintf("%s\nIoU %.3f | recall %.3f | precision %.3f",
          lbl, acc[row, "IoU"], acc[row, "recall"], acc[row, "precision"])
}
plot_stages <- function() {
  op <- par(mfrow = c(1, 3), mar = c(1, 1, 5, 1), cex = FIG_CEX)
  plot(ifel(r_det == 1, 1, NA), col = "firebrick", legend = FALSE, axes = FALSE,
       mar = c(1, 1, 5, 1),
       main = title_acc("Detected burn area (Step 7)", "Step 7 - detected burn area"))
  add_ref()
  plot(ifel(r_fin == 1, 1, NA), col = "firebrick", legend = FALSE, axes = FALSE,
       mar = c(1, 1, 5, 1),
       main = title_acc("Final fire perimeter (Step 8)", "Step 8 - final fire perimeter"))
  add_ref()
  added <- as.int(ifel(r_fin == 1, r_det + r_fin, NA))     # 1 added in Step 8, 2 detected
  coltab(added) <- data.frame(value = 1:2, col = c("#F2B701", "#B22222"))
  plot(added, legend = FALSE, axes = FALSE, mar = c(1, 1, 5, 1),
       main = sprintf("What Step 8 added\n+%.0f ha of enclosed gaps",
                      sum(burn_perimeter$ha) - sum(burn_detected$ha)))
  add_ref()
  par(op)
  add_bottom_legend(fill = c("#B22222", "#F2B701"), lwd = c(NA, NA),
                    legend = c("Burned (detected)", "Enclosed gaps filled in Step 8"))
}
save_png(plot_stages, "fig3_detected_vs_final", w = 3600, h = 1400)

# ---- Figure 4: where the final perimeter misses or exceeds the reference ----
if (has_ref) {
  plot_errors <- function() {
    op <- par(cex = FIG_CEX); on.exit(par(op))
    err <- as.int(ifel(ref == 1 & r_fin == 0, 1, ifel(ref == 0 & r_fin == 1, 2, NA)))
    coltab(err) <- data.frame(value = 1:2, col = c("#D62728", "#E69F00"))
    s <- acc["Step 8 - final fire perimeter", ]
    plot(err, legend = FALSE, axes = FALSE, mar = c(1, 1, 4, 1),
         main = sprintf("%s - final perimeter vs reference\nMissed %.0f ha | Extra %.0f ha",
                        FIRE_NAME, s["missed_ha"], s["extra_ha"]))
    add_ref()
    add_bottom_legend(fill = c("#D62728", "#E69F00"),
                      legend = c("Missed (in reference only)", "Extra (in final perimeter only)"))
  }
  save_png(plot_errors, "fig4_missed_extra", w = 1800, h = 1600)
}

cat("\nOutputs written to:", OUT_DIR, "\n")