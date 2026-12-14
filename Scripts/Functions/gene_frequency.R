genes_occurring_once <- function(x) {
  x <- unlist(x, use.names = FALSE)
  if (length(x) == 0) return(character(0))
  counts <- table(x)
  names(counts)[counts == 1]
}

genes_occurring_multiple <- function(x) {
  x <- unlist(x, use.names = FALSE)
  if (length(x) == 0) return(character(0))
  counts <- table(x)
  names(counts)[counts > 1]
}
