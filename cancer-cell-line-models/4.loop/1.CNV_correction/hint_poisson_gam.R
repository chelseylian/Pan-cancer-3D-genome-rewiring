suppressPackageStartupMessages(library(mgcv))

args <- commandArgs(trailingOnly = TRUE)
input_file <- args[[1]]
output_file <- args[[2]]
log_file <- args[[3]]
pdf_file <- args[[4]]

data <- read.delim(input_file, check.names = FALSE)
fit <- gam(
  rowsum ~ s(gcper) + s(mapscore) + s(cutSitesNumber),
  data = data,
  family = poisson(link = "log")
)

sink(log_file)
print(summary(fit))
sink()

data$expected_coverage <- as.numeric(predict(fit, type = "response"))
data$working_residual <- as.numeric(residuals.gam(fit, type = "working"))
write.table(
  data,
  file = output_file,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

pdf(pdf_file, width = 8, height = 8, family = "Helvetica")
par(mfrow = c(2, 2))
plot(fit)
dev.off()
