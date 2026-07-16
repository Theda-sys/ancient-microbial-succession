

x <- readRDS("../../Sediment_only/MAGs/combined_all_chunks/final_authentication_snapshot.rds")

cat("Top-level class:\n")
print(class(x))

cat("\nObject names:\n")
print(names(x))

cat("\nClasses of each object:\n")
print(sapply(x, class))

cat("\nDimensions / rows:\n")
for (nm in names(x)) {
  obj <- x[[nm]]
  cat("\n", nm, ":\n", sep = "")
  if (is.data.frame(obj) || is.data.frame(as.data.frame(obj))) {
    cat("  class:", paste(class(obj), collapse = ", "), "\n")
    cat("  dim:  ", paste(dim(obj), collapse = " x "), "\n")
    cat("  cols: ", paste(names(obj), collapse = ", "), "\n")
  } else {
    cat("  class:", paste(class(obj), collapse = ", "), "\n")
  }
}
