# extract_class_predictions.R ##################################################################
# Extract predictions above a confidence threshold for the target submodel for a specific class.
# These can be used with the audio data to derive species- and model-specific segments.
#
# CONFIG:
focal_classes = c("olive-sided flycatcher", "western bluebird")
threshold = 0.99
#
# OUTPUT:
path_out = "data/debug/helper_get_class_predictions/" # TODO: Change filepath
#
# INPUT:
path_prediction_data = "data/cache/1_pam/2_agg_raw_predictions/NEW_prediction_data.feather" # TODO: Change filepath
################################################################################################

library(dplyr)
library(readr)
library(purrr)
library(crayon)

message("Loading all prediction data")
pred_data = read_feather(path_prediction_data) # TODO: Read all prediction data as a tibble

for (focal_class in focal_classes) {
  
  # Filter for class predictions
  class_data = pred_data %>%
    filter(common_name == focal_class, confidence_target > threshold)
  message("Found ", nrow(class_data), " predictions for class '", focal_class, "' using threshold ", threshold)
  
  # Store associated audio file path and name
  class_data$dir  = dirname(class_data$file_path)
  class_data$file = sub("\\.BirdNET\\.results\\.csv$", ".wav", basename(class_data$file_path))
  out_dir = paste0(path_out, focal_class)
  
  # Save .csv prediction files matching directory structure
  class_data %>%
    group_split(file_path) %>%
    walk(function(df) {
      
      rel_path = unique(df$file_path)
      
      # Build full output path under out_dir
      full_path = file.path(out_dir, rel_path)
      
      # Create nested directories
      dir.create(dirname(full_path), recursive = TRUE, showWarnings = FALSE)
      
      # Write CSV
      write_csv(df, full_path)
    })
  if (nrow(class_data) > 0) message(crayon::green("Finished extracting predictions to", out_dir))
}
