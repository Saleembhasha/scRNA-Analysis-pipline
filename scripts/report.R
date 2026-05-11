library(rmarkdown)

rmarkdown::render(
  input = "report_template.Rmd",
  output_file = "summary.html"
) 