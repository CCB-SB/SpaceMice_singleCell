
drop_uninformative_genes = function (expr, level2annot) {
  if (class(expr[1, 1]) == "character") {
    expr = as.matrix(expr)
    storage.mode(expr) <- "numeric"
  }
  level2annot = as.character(level2annot)
  summed = rowSums(expr)
  expr = expr[summed != 0, ]
  mod = model.matrix(~level2annot)
  res_mat = pblapply(seq(1, nrow(expr), by = 500), function(i){
    expr_sub = expr[i:min(i+499, nrow(expr)), ]
    fit = lmFit(expr_sub, mod)
    eb = eBayes(fit)
    pF = p.adjust(eb$F.p.value, method = "BH")
    expr_sub = expr_sub[pF < 1e-05, ]
    return(expr_sub)
  }, cl=1)
  do.call(rbind, res_mat)
}


# Function to Read specificity scores from previously generated files
extract_csi = function(d, category_name, category2_name, path){
  res = load_rdata(paste(path, "/ctd_", category2_name, "_", d, ".rda", sep = ""))
  df = data.frame(SI=apply(res[[1]]$specificity, 1, max))
  df[[category_name]] = d
  df$Gene = rownames(df)
  as.data.table(df)
}
