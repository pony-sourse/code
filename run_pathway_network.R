script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
repo_root <- dirname(normalizePath(script, mustWork = TRUE))
source(file.path(repo_root, "config.R"), encoding = "UTF-8")
source(file.path(repo_root, "proteomics", "R", "functional.R"), encoding = "UTF-8")
source(file.path(repo_root, "proteomics", "pathway_figures.R"), encoding = "UTF-8")
output <- file.path(output_root, "network")
dir.create(output, recursive = TRUE, showWarnings = FALSE)
input <- function(name) file.path(network_root, name)
terms <- summarize_metascape_export(input("Metascape_all_terms_with_q.csv"))
top10 <- summarize_cytohubba_top10(input("algorithm_top10.csv"))
counts <- aggregate(significant ~ Category, terms, sum)
write.csv(counts, file.path(output, "enrichment_counts.csv"), row.names = FALSE)
write.csv(top10$support[order(-top10$support$algorithms, top10$support$protein), ],
          file.path(output, "centrality_support.csv"), row.names = FALSE)
write.csv(top10$membership, file.path(output, "cytohubba_membership.csv"))

effects <- read.csv(file.path(proteomic$output_dir, "current_smoker_log2NPX.csv"))
associations <- readLines(file.path(proteomic$output_dir, "candidate_proteins_for_Metascape.txt"))
effect_index <- setNames(effects$log2NPX_per_TWFC_score, toupper(effects$protein))
stopifnot(!anyDuplicated(names(effect_index)))
categories <- c(KEGG = "KEGG Pathway", GO_BP = "GO Biological Processes", Reactome = "Reactome Gene Sets")
for (key in names(categories)) {
  tab <- terms[terms$Category == categories[[key]] & terms$significant, ]
  plot_enrichment(tab, file.path(output, paste0(key, "_enrichment.pdf")))
  folder <- input(key)
  read_export <- function(suffix) {
    read.csv(file.path(folder, paste0(key, suffix, ".csv")), fileEncoding = "UTF-8-BOM")
  }
  selected <- read_export("_top3_terms")
  edges <- read_export("_gene_pathway_links")
  nodes <- read_export("_gene_nodes")
  stopifnot(nrow(selected) == 3L, !anyDuplicated(nodes$Gene),
            all(selected$ID %in% tab$GO), all(edges$Gene %in% nodes$Gene),
            all(toupper(nodes$Gene) %in% toupper(associations)))
  nodes$log2FoldChange <- unname(effect_index[toupper(nodes$Gene)])
  draw_pathway_chord(selected, edges, nodes, file.path(output, paste0(key, "_chord.pdf")))
}

core_edges <- read.csv(input("Core6_edges.csv"), fileEncoding = "UTF-8-BOM")
coordinates <- read.csv(input("node_layout.csv"), fileEncoding = "UTF-8-BOM")
plot_hubs(top10, core_edges, coordinates, file.path(output, "Figure_6g_core_network.pdf"))
plot_upset(top10, file.path(output, "Figure_6h_upset.pdf"))
