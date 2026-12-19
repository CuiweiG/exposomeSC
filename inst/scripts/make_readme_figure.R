## make_readme_figure.R
##
## Draws man/figures/readme_donor_unit.png, the figure of the README, from the
## airway example data shipped with the package, and prints the numbers that
## its caption quotes. Run from the package root, with the package installed:
##   Rscript inst/scripts/make_readme_figure.R
## Needs ggplot2, ggrepel, patchwork, ragg and systemfonts, which the package
## itself does not depend on.

suppressPackageStartupMessages({
    library(exposomeSC)
    library(ggplot2)
    library(patchwork)
})

scee <- readRDS(system.file("extdata", "hlca_airway_subset.rds",
    package = "exposomeSC"))

## The model of the README
fit <- run_sc_exwas(scee, exposure = "smoking", covariates = "chemistry_v3")
res <- as.data.frame(fit[, c("gene", "celltype", "log2FC", "pvalue", "padj_global")])
res <- res[!is.na(res$pvalue), ]
symbol <- SummarizedExperiment::rowData(scee)$symbol
names(symbol) <- rownames(scee)
res$symbol <- unname(symbol[res$gene])
res$sig <- !is.na(res$padj_global) & res$padj_global < 0.05

## (a) The gene with the smallest p-value in basal cells, in the donors that
## enter the basal model: those with at least 10 basal cells, the min_cells
## default of donor_pseudobulk() and run_sc_exwas()
basal <- res[res$celltype == "Basal", ]
top <- basal[which.min(basal$pvalue), ]
pb <- donor_pseudobulk(scee, celltypes = "Basal")[["Basal"]]
donors <- as.character(SummarizedExperiment::colData(pb)$donor_id)

cd <- SummarizedExperiment::colData(scee)
counts <- SummarizedExperiment::assay(scee, "counts")
keep <- cd$cell_type == "Basal" & as.character(cd$donor_id) %in% donors
lib <- Matrix::colSums(counts[, keep, drop = FALSE])
g <- as.numeric(counts[top$gene, keep])
cell_df <- data.frame(donor = as.character(cd$donor_id[keep]),
                      value = log2(1 + 1e6 * g / lib))
donor_count <- tapply(g, cell_df$donor, sum)
donor_lib <- tapply(lib, cell_df$donor, sum)
donor_df <- data.frame(donor = names(donor_count),
    value = log2(1 + 1e6 * as.numeric(donor_count) / as.numeric(donor_lib)),
    n_cells = as.integer(table(cell_df$donor)[names(donor_count)]))

smoking <- exposureData(scee)[donor_df$donor, "smoking"]
groups <- c("Never smokers", "Heavy smokers")
donor_df$group <- factor(groups[smoking + 1L], levels = groups)
cell_df$group <- donor_df$group[match(cell_df$donor, donor_df$donor)]
ord <- donor_df$donor[order(donor_df$group, donor_df$value)]
donor_df$donor <- factor(donor_df$donor, levels = ord)
cell_df$donor <- factor(cell_df$donor, levels = ord)

## Okabe-Ito colour-blind-safe palette, applied by position
okabe_ito <- c("#E69F00", "#56B4E9", "#009E73", "#F0E442",
               "#0072B2", "#D55E00", "#CC79A7", "#000000")
pub_family <- function() {
    families <- systemfonts::system_fonts()$family
    for (f in c("Helvetica", "Arial")) if (f %in% families) return(f)
    "sans"
}
## Every text element at 7 pt or more at the printed width of 180 mm
theme_pub <- function(base = 7) {
    theme_minimal(base_size = base, base_family = pub_family()) +
        theme(text = element_text(colour = "black"),
              axis.text = element_text(size = base, colour = "grey15"),
              axis.title = element_text(size = base + 0.5),
              panel.grid.minor = element_blank(),
              panel.grid.major = element_line(linewidth = 0.25, colour = "grey90"),
              axis.line = element_line(linewidth = 0.35, colour = "grey30"),
              axis.ticks = element_line(linewidth = 0.3, colour = "grey30"),
              strip.text = element_text(size = base, face = "bold"),
              legend.text = element_text(size = base),
              plot.tag = element_text(size = base + 2, face = "bold"))
}
## Panel letters follow the patchwork order below
fig_number_map <- c(a = "one gene, cells and donor sums", b = "all genes, by cell type")

set.seed(1)
pa <- ggplot(cell_df, aes(donor, value)) +
    geom_jitter(width = 0.22, height = 0, size = 0.7, colour = "grey60",
                alpha = 0.8, stroke = 0) +
    geom_point(data = donor_df, aes(fill = group), shape = 21, size = 2.6,
               colour = "white", stroke = 0.4) +
    facet_grid(~ group, scales = "free_x", space = "free_x") +
    scale_fill_manual(values = okabe_ito[c(5, 6)], guide = "none") +
    scale_y_continuous(expand = expansion(mult = c(0.03, 0.06))) +
    labs(x = "Donor", y = bquote(italic(.(top$symbol)) ~ "in basal cells, " *
                                     log[2] * "(1 + CPM)")) +
    theme_pub() +
    theme(panel.grid.major.x = element_blank(),
          axis.text.x = element_text(angle = 45, hjust = 1))

pb2 <- ggplot(res, aes(log2FC, -log10(pvalue))) +
    geom_point(data = res[!res$sig, ], colour = "grey75", size = 0.3,
               alpha = 0.6, stroke = 0) +
    geom_point(data = res[res$sig, ], colour = okabe_ito[8], size = 1.1) +
    ggrepel::geom_text_repel(data = res[res$sig, ], aes(label = symbol),
        size = 7 / .pt, fontface = "italic", family = pub_family(),
        segment.size = 0.2, min.segment.length = 0, box.padding = 0.3,
        seed = 1, max.overlaps = Inf) +
    facet_wrap(~ celltype, nrow = 1) +
    scale_x_continuous(labels = scales::label_number(style_negative = "minus")) +
    labs(x = bquote(log[2] ~ "fold change, heavy against never smokers"),
         y = bquote("\u2212" * log[10] ~ italic(p))) +
    theme_pub()

fig <- pa + pb2 + plot_layout(widths = c(1, 1.9)) +
    plot_annotation(tag_levels = "a")
## Drawn 150 mm wide and saved at 360 dpi, so the PNG keeps its pixel width
## while the text stays readable at the width a README is shown
ggsave(file.path("man", "figures", "readme_donor_unit.png"), fig,
       width = 150, height = 70, units = "mm", dpi = 360, bg = "white",
       device = ragg::agg_png)

cat(sprintf("panel a gene: %s (%s), log2FC %.2f, p %.3g, padj_global %.3g\n",
            top$symbol, top$gene, top$log2FC, top$pvalue, top$padj_global))
cat(sprintf("basal donors in the model: %d (%s); basal cells of these donors: %d, of which %d with no count of %s\n",
            nrow(donor_df), paste(sprintf("%s %d", levels(donor_df$group), tabulate(donor_df$group)), collapse = ", "),
            nrow(cell_df), sum(g == 0), top$symbol))
cat("cells per donor:", paste(sprintf("%s %d", donor_df$donor, donor_df$n_cells), collapse = ", "), "\n")
cat("features tested per cell type:\n"); print(table(res$celltype))
cat("features at padj_global < 0.05 per cell type:\n"); print(table(factor(res$celltype[res$sig], levels = unique(res$celltype))))
print(res[res$sig, c("symbol", "gene", "celltype", "log2FC", "pvalue", "padj_global")][order(res$pvalue[res$sig]), ], row.names = FALSE)
