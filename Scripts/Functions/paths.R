.DEFAULT_DATA_ROOTS <- c(
  "/local/s8frgran/Space_Mice_SingleCell/data/data",
  "/home/friederike/Mounts/core4/local/s8frgran/Space_Mice_SingleCell/data/data"
)

get_data_root <- function(config_file = "general.config.yaml", required = TRUE) {
  candidates <- character(0)

  from_env <- Sys.getenv("SPACE_MICE_DATA_ROOT", unset = "")
  if (nzchar(from_env)) candidates <- c(candidates, from_env)

  if (file.exists(config_file) && requireNamespace("yaml", quietly = TRUE)) {
    cfg <- yaml::yaml.load_file(config_file)
    from_config <- unlist(cfg$Paths$data_root, use.names = FALSE)
    if (length(from_config) > 0) {
      candidates <- c(candidates, from_config[nzchar(from_config)])
    }
  }

  candidates <- c(candidates, .DEFAULT_DATA_ROOTS)
  candidates <- unique(candidates)

  existing <- Filter(dir.exists, candidates)
  if (length(existing) > 0) return(existing[1])

  if (required) {
    stop(
      "Could not resolve the data root. None of these exist:\n  ",
      paste(candidates, collapse = "\n  "),
      "\nSet the SPACE_MICE_DATA_ROOT environment variable or Paths.data_root ",
      "in ", config_file, "."
    )
  }
  if (length(candidates) > 0) candidates[1] else NA_character_
}
