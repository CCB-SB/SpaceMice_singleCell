plotBCmetric <- function(bcmvn_pbmc){
  pK=as.numeric(as.character(bcmvn_pbmc$pK))
  BCmetric=bcmvn_pbmc$BCmetric
  pK_choose = pK[which(BCmetric %in% max(BCmetric))]
  
  par(mar=c(5,4,4,8)+1,cex.main=1.2,font.main=2)
  plot(x = pK, y = BCmetric, pch = 16,type="b",
       col = "blue",lty=1)
  abline(v=pK_choose,lwd=2,col='red',lty=2)
  title("The BCmvn distributions")
  text(pK_choose,max(BCmetric),as.character(pK_choose),pos = 4,col = "red")
}

performDoubletFinder<- function(pbmc){
  nExp_poi <- round(0.075*nrow(pbmc@meta.data))
  print(pbmc)
  sweep.res.list <- paramSweep_v3(pbmc, PCs = 1:30, sct=FALSE, num.cores =4)
  sweep.stats <- summarizeSweep(sweep.res.list, GT = FALSE) 
  bcmvn <- find.pK(sweep.stats)
  pK = as.numeric(as.character(bcmvn$pK))
  BCmetric <- bcmvn$BCmetric
  pK_choose = pK[which(BCmetric %in% max(BCmetric))]
  print("Still alive")
  return(doubletFinder_v3(pbmc, PCs = 1:30, pN = 0.25, pK = pK_choose, nExp = nExp_poi, sct = FALSE))
}
