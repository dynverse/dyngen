# These tests download from file:// urls, so they do not need a network connection.

file_url <- function(path) {
  path <- normalizePath(path, winslash = "/", mustWork = FALSE)
  paste0("file://", if (startsWith(path, "/")) "" else "/", path)
}

# a directory with a readable rds file and an empty cache, and the object stored in the file
download_setup <- function() {
  dir <- tempfile("dyngen_caching_")
  dir.create(file.path(dir, "remote"), recursive = TRUE)

  object <- matrix(seq_len(200000), nrow = 400)
  remote <- file.path(dir, "remote", "object.rds")
  saveRDS(object, remote)

  list(
    dir = dir,
    object = object,
    remote = remote,
    cache_dir = file.path(dir, "cache", "nested"),
    cached = file.path(dir, "cache", "nested", "object.rds")
  )
}

# overwrite a file with the first part of a valid rds file, as an interrupted download would
truncate_file <- function(path, from = path) {
  bytes <- readBin(from, "raw", n = file.size(from))
  writeBin(head(bytes, length(bytes) %/% 3), path)
}

test_that("a downloaded file is cached and reused", {
  setup <- download_setup()
  on.exit(unlink(setup$dir, recursive = TRUE), add = TRUE)

  out <- .download_cacheable_file(file_url(setup$remote), setup$cache_dir, verbose = FALSE)
  expect_equal(out, setup$object)
  expect_equal(list.files(setup$cache_dir, all.files = TRUE, no.. = TRUE), "object.rds")

  # the second call does not need the remote file any more
  file.remove(setup$remote)
  out <- .download_cacheable_file(file_url(setup$remote), setup$cache_dir, verbose = FALSE)
  expect_equal(out, setup$object)
})

test_that("a cache directory with or without a trailing slash is the same directory", {
  setup <- download_setup()
  on.exit(unlink(setup$dir, recursive = TRUE), add = TRUE)

  .download_cacheable_file(file_url(setup$remote), paste0(setup$cache_dir, "/"), verbose = FALSE)
  expect_true(file.exists(setup$cached))
})

test_that("nothing is cached without a cache directory", {
  setup <- download_setup()
  on.exit(unlink(setup$dir, recursive = TRUE), add = TRUE)
  before <- list.files(tempdir(), all.files = TRUE, no.. = TRUE)

  out <- .download_cacheable_file(file_url(setup$remote), NULL, verbose = FALSE)

  expect_equal(out, setup$object)
  expect_setequal(list.files(tempdir(), all.files = TRUE, no.. = TRUE), before)
})

test_that("an incomplete download does not end up in the cache", {
  setup <- download_setup()
  on.exit(unlink(setup$dir, recursive = TRUE), add = TRUE)
  complete <- file.path(setup$dir, "complete.rds")
  file.copy(setup$remote, complete)
  truncate_file(setup$remote)

  expect_error(
    .download_cacheable_file(file_url(setup$remote), setup$cache_dir, verbose = FALSE),
    "incomplete"
  )
  expect_equal(list.files(setup$cache_dir, all.files = TRUE, no.. = TRUE), character(0))

  # once the download works, so does the call
  file.copy(complete, setup$remote, overwrite = TRUE)
  out <- .download_cacheable_file(file_url(setup$remote), setup$cache_dir, verbose = FALSE)
  expect_equal(out, setup$object)
})

test_that("a failed download does not end up in the cache", {
  setup <- download_setup()
  on.exit(unlink(setup$dir, recursive = TRUE), add = TRUE)
  file.remove(setup$remote)

  expect_error(
    .download_cacheable_file(file_url(setup$remote), setup$cache_dir, verbose = FALSE),
    "Cannot download file"
  )
  expect_equal(list.files(setup$cache_dir, all.files = TRUE, no.. = TRUE), character(0))
})

test_that("a partial file left in the cache by an interrupted download is replaced", {
  setup <- download_setup()
  on.exit(unlink(setup$dir, recursive = TRUE), add = TRUE)
  dir.create(setup$cache_dir, recursive = TRUE)
  truncate_file(setup$cached, from = setup$remote)

  out <- .download_cacheable_file(file_url(setup$remote), setup$cache_dir, verbose = FALSE)

  expect_equal(out, setup$object)
  expect_equal(readRDS(setup$cached), setup$object)
  expect_equal(list.files(setup$cache_dir, all.files = TRUE, no.. = TRUE), "object.rds")
})
