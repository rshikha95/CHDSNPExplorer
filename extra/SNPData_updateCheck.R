# --- File: R/check_SNPsDataUpdates.R ---

#' Download a File Only If It's Newer on the SNPs database Server
#'
#' This function checks the 'Last-Modified' and 'Content-Length' headers of a remote file
#' against a local copy. It downloads the file only if the local version is missing,
#' older or a different size than the remote version.
#'
#' @param url The URL of the file to download.
#' @param destfile The local file path where the file should be saved.
#'
#' @return Returns TRUE if a download was performed, FALSE otherwise.
#'
#' @import httr
#' @export
download_if_newer <- function(url, destfile) {

  message(paste("Checking for updates for:", basename(destfile)))

  # Default is to assume we don't need to download
  should_download <- FALSE

  if (!file.exists(destfile)) {
    message(" -> Local file does not exist. Download is required.")
    should_download <- TRUE
  } else {
    tryCatch({
      # Get local file info
      local_info <- file.info(destfile)
      local_mtime <- local_info$mtime
      local_size <- local_info$size

      # Get remote file headers with a HEAD request
      response <- httr::HEAD(url, httr::timeout(10)) # 10-second timeout

      if (httr::status_code(response) == 200) {
        server_headers <- httr::headers(response)
        server_mtime_str <- server_headers[["last-modified"]]
        server_size_str <- server_headers[["content-length"]]

        # --- Comparison Logic ---

        # 1. Compare by Last-Modified date (most reliable)
        if (!is.null(server_mtime_str)) {
          # Parse the standard HTTP date format
          server_mtime <- strptime(server_mtime_str, "%a, %d %b %Y %H:%M:%S GMT", tz = "GMT")

          message(paste(" -> Local file date:", local_mtime))
          message(paste(" -> Server file date:", server_mtime))

          if (server_mtime > local_mtime) {
            message(" -> Server file is newer. Download is required.")
            should_download <- TRUE
          }
        }

        # 2. Fallback: Compare by Content-Length (file size) if dates are identical or missing
        if (!should_download && !is.null(server_size_str)) {
          server_size <- as.numeric(server_size_str)
          message(paste(" -> Local file size:", local_size))
          message(paste(" -> Server file size:", server_size))

          if (server_size != local_size) {
            message(" -> Server file size is different. Download is required.")
            should_download <- TRUE
          }
        }

        if (!should_download) {
          message(" -> Local file is up-to-date.")
        }

      } else {
        warning("Could not get headers from server (Status: ", httr::status_code(response), "). Assuming download is needed.")
        should_download <- TRUE
      }
    }, error = function(e) {
      warning("An error occurred while checking file freshness. Assuming download is needed. Error: ", e$message)
      should_download <- TRUE
    })
  }

  # --- Perform Download if Needed ---
  if (should_download) {
    message(" -> Downloading file from: ", url)
    tryCatch({
      dl_req <- httr::GET(url, httr::write_disk(destfile, overwrite = TRUE), httr::progress())
      if (httr::status_code(dl_req) == 200) {
        message(" -> Download complete.")
        return(TRUE)
      } else {
        warning("Download failed with HTTP status: ", httr::status_code(dl_req))
        return(FALSE)
      }
    }, error = function(e) {
      warning("Download failed with an error: ", e$message)
      return(FALSE)
    })
  } else {
    return(FALSE) # No download was performed
  }
}
