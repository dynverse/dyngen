#' @importFrom utils download.file
.download_cacheable_file <- function(url, cache_dir, verbose) {
  file <-
    if (is.null(cache_dir)) {
      NULL
    } else {
      paste0(
        sub("/*$", "/", cache_dir),
        sub(".*/", "", url)
      )
    }

  if (!is.null(file) && file.exists(file)) {
    cached <- tryCatch(readRDS(file), error = function(e) NULL)
    if (!is.null(cached)) {
      return(cached)
    }

    # an interrupted download by dyngen <= 1.1.1 left a partial file in the cache
    if (verbose) cat("Cached file '", file, "' cannot be read, downloading it again\n", sep = "")
    file.remove(file)
  }

  # Download to a temporary file and only move it into the cache once it has been read back.
  # A download that fails, gets interrupted or is still being written by another process
  # is then never mistaken for a cached file.
  download_dir <- if (is.null(file)) tempdir() else dirname(file)
  if (!dir.exists(download_dir)) {
    dir.create(download_dir, recursive = TRUE)
  }
  download <- tempfile(pattern = "download_", tmpdir = download_dir, fileext = ".part")
  on.exit(unlink(download), add = TRUE)

  problem <- tryCatch(
    {
      status <- suppressWarnings(
        utils::download.file(url, destfile = download, quiet = !verbose, mode = "wb")
      )
      if (status != 0) paste0("status ", status) else NULL
    },
    error = function(e) conditionMessage(e)
  )
  if (!is.null(problem)) {
    stop("Cannot download file from ", url, " (", problem, ")", call. = FALSE)
  }

  out <- tryCatch(
    readRDS(download),
    error = function(e) stop("The file downloaded from ", url, " is incomplete or not an rds file", call. = FALSE)
  )

  if (!is.null(file)) {
    # this fails if another process put the file there in the meantime, which is fine
    suppressWarnings(file.rename(download, file))
  }

  out
}
