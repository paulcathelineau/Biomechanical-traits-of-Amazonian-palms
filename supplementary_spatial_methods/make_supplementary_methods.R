# ============================================================================
# make_supplementary_methods.R  —  launcher
# Renders Supplementary_Methods_Spatial_Pipeline.Rmd to Word with NATIVE,
# NUMBERED math equations (OMML / Cambria Math) via bookdown + pandoc, and
# (re)builds the pipeline figure inside the Rmd.
#   source("supplementary_spatial_methods/make_supplementary_methods.R")
# ============================================================================

# RStudio ships pandoc; point rmarkdown at it when run through Rscript.
if (!nzchar(Sys.getenv("RSTUDIO_PANDOC")) || !rmarkdown::pandoc_available()) {
  cand <- c("C:/Program Files/RStudio/resources/app/bin/quarto/bin/tools",
            "C:/Program Files/RStudio/bin/pandoc",
            "C:/Program Files/RStudio/resources/app/bin/pandoc")
  hit <- cand[file.exists(file.path(cand, "pandoc.exe"))]
  if (length(hit)) Sys.setenv(RSTUDIO_PANDOC = hit[1])
}
stopifnot(rmarkdown::pandoc_available())

root <- tryCatch(here::here(), error = function(e) "E:/R/04082025_MAIN_QII")
rmd  <- file.path(root, "supplementary_spatial_methods",
                  "Supplementary_Methods_Spatial_Pipeline.Rmd")

# ----------------------------------------------------------------------------
# Pandoc renders native OMML equations but does not print visible equation
# numbers in Word. This adds a right-aligned "(n)" to every DISPLAY equation
# paragraph (identified by <m:oMathPara>), numbered in document order.
# ----------------------------------------------------------------------------
add_equation_numbers <- function(docx, right_pos = 9020) {
  stopifnot(requireNamespace("zip", quietly = TRUE))
  td <- file.path(tempdir(), paste0("dx", as.integer(Sys.time())))
  unlink(td, recursive = TRUE); dir.create(td)
  utils::unzip(docx, exdir = td)
  f <- file.path(td, "word", "document.xml")
  xml <- readChar(f, file.info(f)$size, useBytes = TRUE); Encoding(xml) <- "UTF-8"
  parts <- strsplit(xml, "</w:p>", fixed = TRUE)[[1]]
  n <- 0L
  tabs <- paste0("<w:tabs><w:tab w:val=\"right\" w:pos=\"", right_pos, "\"/></w:tabs>")
  for (i in seq_along(parts)) {
    if (grepl("<m:oMathPara", parts[i], fixed = TRUE)) {
      n <- n + 1L
      if (grepl("<w:pStyle", parts[i]))
        parts[i] <- sub("(<w:pStyle[^>]*/>)", paste0("\\1", tabs), parts[i])
      else if (grepl("<w:pPr>", parts[i], fixed = TRUE))
        parts[i] <- sub("<w:pPr>", paste0("<w:pPr>", tabs), parts[i], fixed = TRUE)
      else
        parts[i] <- sub("(<w:p\\b[^>]*>)", paste0("\\1<w:pPr>", tabs, "</w:pPr>"), parts[i])
      parts[i] <- paste0(parts[i],
        "<w:r><w:tab/><w:t xml:space=\"preserve\">(", n, ")</w:t></w:r>")
    }
  }
  con <- file(f, open = "wb"); writeBin(charToRaw(enc2utf8(paste(parts, collapse = "</w:p>"))), con); close(con)
  files <- list.files(td, recursive = TRUE, all.files = TRUE, no.. = TRUE)
  file.remove(docx); zip::zip(zipfile = docx, files = files, root = td)
  unlink(td, recursive = TRUE)
  cat("[OK] numbered", n, "display equations\n")
}

out <- tryCatch({
  rmarkdown::render(rmd, output_file = "Supplementary_Methods_Spatial_Pipeline.docx",
                    quiet = TRUE); "Supplementary_Methods_Spatial_Pipeline.docx"
}, error = function(e) {
  message("[!] canonical target locked/failed (", conditionMessage(e), ") -> _NEW")
  rmarkdown::render(rmd, output_file = "Supplementary_Methods_Spatial_Pipeline_NEW.docx",
                    quiet = TRUE); "Supplementary_Methods_Spatial_Pipeline_NEW.docx"
})
add_equation_numbers(file.path(root, "supplementary_spatial_methods", out))
cat("[OK] rendered:", out, "\n")
