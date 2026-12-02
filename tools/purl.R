# Versi R dari tools/purl.py: ubah semua rmd/*.Rmd menjadi R/*.R memakai knitr::purl
for (f in list.files("rmd", pattern = "^[0-9]{2}_.*[.]Rmd$", full.names = TRUE))
  knitr::purl(f, output = file.path("R", sub("[.]Rmd$", ".R", basename(f))), documentation = 1, quiet = TRUE)
