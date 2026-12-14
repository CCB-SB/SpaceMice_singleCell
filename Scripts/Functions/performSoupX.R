performSoupX <- function(x, igGenes=NA, forceAccept = FALSE, removeContaminated = FALSE){
  new = NA
  corrected = FALSE
  sc = NULL

  tryCatch({
    sc <- autoEstCont(x, tfidfMin=0.5, forceAccept=forceAccept)
    new= adjustCounts(sc)
    corrected = TRUE
  }, error = function(e){print(e)})
  print(igGenes)
  if (removeContaminated & !corrected) return(NULL)
  if (corrected == FALSE) {tryCatch({
    if (is.na(igGenes)[1]) stop("SoupX was unsuccessful for at least one sample. Please provide a list of genes to estimate the contamination fraction or set forceAccept=TRUE")
    print("Use manually defined genes")
    useToEst = estimateNonExpressingCells(x, nonExpressedGeneList = list(IG = igGenes))
    sc = calculateContaminationFraction(x, list(IG = igGenes), useToEst = useToEst)
    new= adjustCounts(sc)
    corrected = TRUE
  }, error = function(e){print(e)})}
  if (corrected == FALSE) {
    print("Use cluster = FALSE");
    useToEst = estimateNonExpressingCells(x, nonExpressedGeneList = list(IG = igGenes), clusters = FALSE)
    sc = calculateContaminationFraction(x, list(IG = igGenes), useToEst = useToEst)
    new= adjustCounts(sc)
  }

  cont_frac <- tryCatch(sc$metaData$rho[1], error = function(e) NA_real_)
  attr(new, "contamination_fraction") <- cont_frac

  return(new)
}
