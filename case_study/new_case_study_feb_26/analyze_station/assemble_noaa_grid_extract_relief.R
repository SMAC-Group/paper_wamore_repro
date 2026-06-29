rm(list = ls())

library(terra)
library(maps)

input_dir <- "R/new_case_study_feb_26/analyze_station/data/relief_manual_tiles"
output_dir <- input_dir

pal <- read.table("R/case_study/color/ETOPO1.pg")
pal <- as.matrix(pal[nrow(pal):1, ])
relief_breaks <- unique(c(-11500, pal[, 1]))
relief_cols <- apply(
  pal,
  1,
  function(row) {
    grDevices::rgb(
      red = row[2] / 256,
      green = row[3] / 256,
      blue = row[4] / 256,
      alpha = 0.22
    )
  }
)

merged_tif_path <- file.path(
  output_dir,
  "merged_relief_from_manual_noaa_tiles.tif"
)

preview_pdf_path <- file.path(
  output_dir,
  "merged_relief_from_manual_noaa_tiles_preview.pdf"
)

dir.create(input_dir, recursive = TRUE, showWarnings = FALSE)
tile_paths <- sort(list.files(
  path = input_dir,
  pattern = "\\.tiff$",
  full.names = TRUE,
  ignore.case = TRUE
))

if (length(tile_paths) == 0) {
  stop("No .tiff files found in the manual relief folder.")
}

message("Found ", length(tile_paths), " tile(s)")
message(paste(tile_paths, collapse = "\n"))

message("Loading rasters into memory...")
tile_rasters <- lapply(tile_paths, terra::rast)
message("Finished loading ", length(tile_rasters), " raster(s).")

merge_start_time <- Sys.time()
merged_relief <- tile_rasters[[1]]

if (length(tile_rasters) == 1) {
  message("Only one tile found; skipping merge step.")
} else {
  message("Starting merge of ", length(tile_rasters), " tiles...")

  for (i in 2:length(tile_rasters)) {
    tile_start_time <- Sys.time()
    tiles_done <- i - 1
    tiles_remaining <- length(tile_rasters) - i

    message(
      sprintf(
        "[%d/%d] Merging %s",
        i,
        length(tile_rasters),
        basename(tile_paths[i])
      )
    )

    merged_relief <- terra::merge(merged_relief, tile_rasters[[i]])

    tile_elapsed_secs <- as.numeric(difftime(Sys.time(), tile_start_time, units = "secs"))
    total_elapsed_secs <- as.numeric(difftime(Sys.time(), merge_start_time, units = "secs"))
    avg_secs_per_merge <- total_elapsed_secs / tiles_done
    eta_secs <- avg_secs_per_merge * tiles_remaining

    message(
      sprintf(
        "Completed in %.1f s | elapsed %.1f min | estimated remaining %.1f min",
        tile_elapsed_secs,
        total_elapsed_secs / 60,
        eta_secs / 60
      )
    )
  }

  total_merge_secs <- as.numeric(difftime(Sys.time(), merge_start_time, units = "secs"))
  message(sprintf("Merge completed in %.1f minutes.", total_merge_secs / 60))
}


terra::writeRaster(
  merged_relief,
  filename = merged_tif_path,
  overwrite = TRUE,
  gdal = c("COMPRESS=DEFLATE", "PREDICTOR=2", "ZLEVEL=9")
)
beepr::beep()
# Downsample only for plotting speed; the saved GeoTIFF keeps full resolution.
plot_relief <- terra::aggregate(merged_relief, fact = 4, fun = "mean")

grDevices::pdf(preview_pdf_path, width = 11, height = 7)
par(mar = c(4, 4, 2, 1))
plot(
  plot_relief,
  main = "Merged relief from manual NOAA Grid Extract tiles",
  xlab = "Longitude",
  ylab = "Latitude",
  col = relief_cols,
  breaks = relief_breaks,
  axes = TRUE,
  legend = TRUE
)
maps::map("world", add = TRUE, col = "black", lwd = 0.6)
box()
grDevices::dev.off()

message("Wrote merged relief to: ", merged_tif_path)
message("Wrote preview plot to: ", preview_pdf_path)
print(merged_relief)
