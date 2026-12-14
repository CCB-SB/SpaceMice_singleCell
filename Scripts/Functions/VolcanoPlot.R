make_volcano_plot_def = function(dge, Colors, fc_limit=1, show_label=T) {

  dge$color <- unlist(lapply(1: length(dge$p_val_adj), function(i) (if (dge$p_val_adj[i]<0.05 & abs(dge$avg_log2FC[i])>1) dge$Tissue[i] else "0")))
  ggplot(dge, aes(x=avg_log2FC, y=-log10(p_val_adj), color= color ))  +
    geom_point(alpha = 0.5, size=0.5, shape=16) +
    labs(size="Mean(count/cell)     ") +
    scale_y_continuous(limits=c(0,150))+
    scale_color_manual(name="", values=Colors) +
    scale_size(range = c(0, 2)) +
    geom_hline(yintercept = -log10(0.05), color="lightgrey", linetype="dashed") +
    geom_vline(xintercept = -fc_limit, color="lightgrey", linetype="dashed") + geom_vline(xintercept = fc_limit, color="lightgrey", linetype="dashed") +
    xlab(bquote(log[2]~fold~change)) + ylab(bquote(-log[10]~adjusted~P-value))+theme_bw() +
    theme(panel.grid.major = element_blank(),panel.grid.minor = element_blank())+
    theme(legend.position = "bottom", legend.box="vertical", legend.margin=margin())+
    theme(strip.text = element_text(colour = 'white'))
}

make_volcano_plot = function(dge, fc_limit=0.5, show_label=T) {
  dge[order(abs(dge$avg_log2FC) * -log10(dge$p_val_adj)),] %>% ggplot(aes(x=avg_log2FC, y=-log10(p_val_adj), color= category)) + facet_grid(.~celltype) +
    geom_point() +
    labs(size="Mean(count/cell)     ") +
    scale_fill_manual(name="", values=c("Not deregulated"="lightgrey", "Sig. upregulated"="#d6604d", "Sig. downregulated"="#4393c3"), labels=c("Not deregulated"="Not significant", "Sig. upregulated"="Significantly higher", "Sig. downregulated"="Significantly lower")) +
    scale_color_manual(name="", values=c("Not deregulated"="lightgrey", "Sig. upregulated"="#d6604d", "Sig. downregulated"="#4393c3"), labels=c("Not deregulated"="Not significant", "Sig. upregulated"="Significantly higher", "Sig. downregulated"="Significantly lower")) +
    scale_size(range = c(0, 2)) +
    geom_hline(yintercept = -log10(0.05), color="lightgrey", linetype="dashed") +
    geom_vline(xintercept = -fc_limit, color="lightgrey", linetype="dashed") + geom_vline(xintercept = fc_limit, color="lightgrey", linetype="dashed") +
    xlab(bquote(log[2]~fold~change)) + ylab(bquote(-log[10]~adjusted~P-value))+theme_bw() +
    theme(panel.grid.major = element_blank(),panel.grid.minor = element_blank())+
    theme(legend.position = "bottom", legend.box="vertical", legend.margin=margin())+
    theme(strip.text = element_text(colour = 'white'))
}

make_volcano_plot_single = function(dge, fc_limit=0.5, show_label=T) {
  dge[order(abs(dge$avg_log2FC) * -log10(dge$p_val_adj)),] %>% ggplot(aes(x=avg_log2FC, y=-log10(p_val_adj), color= category)) +
    geom_point() +
    labs(size="Mean(count/cell)     ") +
    scale_fill_manual(name="", values=c("Not deregulated"="lightgrey", "Sig. upregulated"="#d6604d", "Sig. downregulated"="#4393c3"), labels=c("Not deregulated"="Not significant", "Sig. upregulated"="Significantly higher", "Sig. downregulated"="Significantly lower")) +
    scale_color_manual(name="", values=c("Not deregulated"="lightgrey", "Sig. upregulated"="#d6604d", "Sig. downregulated"="#4393c3"), labels=c("Not deregulated"="Not significant", "Sig. upregulated"="Significantly higher", "Sig. downregulated"="Significantly lower")) +
    scale_size(range = c(0, 2)) +
    geom_hline(yintercept = -log10(0.05), color="lightgrey", linetype="dashed") +
    geom_vline(xintercept = -fc_limit, color="lightgrey", linetype="dashed") + geom_vline(xintercept = fc_limit, color="lightgrey", linetype="dashed") +
    xlab(bquote(log[2]~fold~change)) + ylab(bquote(-log[10]~adjusted~P-value))+theme_bw() +
    theme(panel.grid.major = element_blank(),panel.grid.minor = element_blank())+
    theme(legend.position = "bottom", legend.box="vertical", legend.margin=margin())+
    theme(strip.text = element_text(colour = 'white'))
}
