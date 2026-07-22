# This R script scans the current directory, identifies all packages loaded via library() or require(), and outputs their installed version numbers.

# 1. Get all .R files in the current directory
files <- list.files(path = ".", pattern = "\\.R$", full.names = TRUE, recursive = FALSE)

if (length(files) == 0) {
  stop("No .R files found in the current directory.")
}

# 2. Function to extract package names from a file
get_packages_from_file <- function(filepath) {
  # Read the file line by line
  lines <- readLines(filepath, warn = FALSE)
  
  # Remove comments (anything after a #)
  lines <- sub("#.*", "", lines)
  
  # Regex to find library() or require() calls
  # Captures: library(pkgName) or library("pkgName") or library('pkgName')
  pattern <- "(?:library|require)\\s*\\(\\s*['\"]?([a-zA-Z0-9\\.]+)['\"]?\\s*\\)"
  
  matches <- regmatches(lines, gregexpr(pattern, lines))
  
  # Extract just the package names from the matches
  packages <- unlist(lapply(unlist(matches), function(x) {
    sub(pattern, "\\1", x)
  }))
  
  return(packages)
}

# 3. Collect all packages found across all files
all_packages <- unique(unlist(lapply(files, get_packages_from_file)))

# 4. Check versions and compile results
if (is.null(all_packages) || length(all_packages) == 0) {
  cat("No libraries found in the scripts.\n")
} else {
  
  results <- data.frame(
    Package = character(),
    Version = character(),
    stringsAsFactors = FALSE
  )
  
  installed_pkgs <- installed.packages()[, "Package"]
  
  for (pkg in all_packages) {
    if (pkg %in% installed_pkgs) {
      ver <- as.character(packageVersion(pkg))
    } else {
      ver <- "Not Installed"
    }
    
    results <- rbind(results, data.frame(Package = pkg, Version = ver))
  }
  
  # Sort alphabetically
  results <- results[order(results$Package), ]
  
  # 5. Print the output
  cat(sprintf("\nFound %d unique libraries in %d script(s):\n", nrow(results), length(files)))
  print(results, row.names = FALSE)
}
