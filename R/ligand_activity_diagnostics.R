#' @title Knock out a gene in data sources of the prior model networks
#'
#' @description \code{knockout_gene_networks} Remove the interactions of a gene from selected data sources of the source-annotated ligand-receptor, signaling and gene regulatory networks. Build a model from the returned networks in the same way as the reference model to see how the knock-out changes the regulatory potential scores and the ligand activities (see \code{assess_gene_knockout}).
#'
#' @usage
#' knockout_gene_networks(gene, lr_network, sig_network, gr_network, sources = NULL, edges = "all")
#'
#' @param gene Character vector with the symbol(s) of the gene(s) to knock out.
#' @inheritParams construct_weighted_networks
#' @param sources Character vector with the data sources (values of the column \code{source} of the networks) from which the gene is removed. Default: NULL, all data sources.
#' @param edges Which interactions of the gene to remove from these data sources. "all" (default): every interaction in which the gene appears, as \code{from} or as \code{to}, in all three networks. "incoming": the interactions pointing to the gene in all three networks, i.e. the gene as target of a regulator, as receptor of a ligand or as downstream node in signaling. "target": only the gene regulatory interactions pointing to the gene, i.e. the gene as target gene; ligand-receptor and signaling data sources are left unchanged. With "target" and a gene that keeps other interactions, only the gene's own regulatory potential scores change. With "incoming" or "all", removing signaling interactions changes the personalized PageRank step and thereby the scores of other genes too.
#'
#' @return A list with the elements $lr_network, $sig_network and $gr_network: the input networks without the removed interactions; and $removed_edges: a tibble with the columns network ("lr", "sig" or "gr"), from, to and source, listing the removed interactions.
#'
#' @examples
#' \dontrun{
#' lr_network = readRDS(url("https://zenodo.org/record/7074291/files/lr_network_mouse_21122021.rds"))
#' sig_network = readRDS(url("https://zenodo.org/record/7074291/files/signaling_network_mouse_21122021.rds"))
#' gr_network = readRDS(url("https://zenodo.org/record/7074291/files/gr_network_mouse_21122021.rds"))
#' # remove the gene regulatory interactions pointing to Irf7 in the KnockTF data source
#' knockout = knockout_gene_networks("Irf7", lr_network, sig_network, gr_network, sources = "KnockTF", edges = "target")
#' knockout$removed_edges
#' }
#'
#' @export
#'
knockout_gene_networks = function(gene, lr_network, sig_network, gr_network, sources = NULL, edges = "all"){
  # input check
  if (!is.character(gene) | length(gene) == 0)
    stop("gene must be a character vector")
  if (!is.data.frame(lr_network) | !is.data.frame(sig_network) | !is.data.frame(gr_network))
    stop("lr_network, sig_network and gr_network must be data frames or tibbles")
  if (!all(c("from", "to", "source") %in% colnames(lr_network)) | !all(c("from", "to", "source") %in% colnames(sig_network)) | !all(c("from", "to", "source") %in% colnames(gr_network)))
    stop("lr_network, sig_network and gr_network must contain the columns from, to and source")
  all_sources = unique(c(lr_network$source, sig_network$source, gr_network$source))
  if (is.null(sources))
    sources = all_sources
  if (!is.character(sources))
    stop("sources must be NULL or a character vector")
  if (!all(sources %in% all_sources))
    stop("These sources are not in the networks: ", paste(setdiff(sources, all_sources), collapse = ", "))
  if (length(edges) != 1 || !edges %in% c("all", "incoming", "target"))
    stop("edges must be 'all', 'incoming' or 'target'")

  requireNamespace("dplyr")

  networks = list(lr = lr_network, sig = sig_network, gr = gr_network)

  # Per network: TRUE for the interactions to remove, i.e. the interactions of the selected sources that
  # involve the gene in the way that 'edges' asks for
  to_remove = lapply(names(networks), function(layer){
    network = networks[[layer]]
    involves_gene = switch(edges,
                           all = network$from %in% gene | network$to %in% gene,
                           incoming = network$to %in% gene,
                           # "target" only concerns the gene regulatory network: the gene as target gene
                           target = network$to %in% gene & layer == "gr")
    involves_gene & network$source %in% sources
  })
  names(to_remove) = names(networks)

  # One table with all removed interactions; unname() drops the Entrez ids that the Zenodo networks
  # carry as names of from and to
  removed_edges = lapply(names(networks), function(layer){
    tibble(network = layer,
           from = unname(networks[[layer]]$from[to_remove[[layer]]]),
           to = unname(networks[[layer]]$to[to_remove[[layer]]]),
           source = networks[[layer]]$source[to_remove[[layer]]])
  }) %>% bind_rows()

  if (nrow(removed_edges) == 0)
    warning("The selected data sources contain no interactions of ", paste(gene, collapse = ", "),
            " to remove with edges = '", edges, "'; the networks are returned unchanged.")

  return(list(lr_network = lr_network[!to_remove$lr, ],
              sig_network = sig_network[!to_remove$sig, ],
              gr_network = gr_network[!to_remove$gr, ],
              removed_edges = removed_edges))
}
#' @title Compare ligand activities and regulatory potential scores between two ligand-target matrices
#'
#' @description \code{compare_ligand_target_matrices} Predict ligand activities with two ligand-target matrices (e.g. a reference model and a model with a gene knocked out, or two model versions) and relate the changes in regulatory potential to the changes in ligand activity.\cr
#' A ligand's aupr_corrected only depends on the order of the evaluated genes (the gene set and background genes that are rows of the matrix) in the ligand's column. A change in regulatory potential therefore changes aupr_corrected only when it moves gene set genes past background genes, or changes tie blocks (genes with exactly the same score). Rescaling a column, reordering genes within the gene set or within the background, and changing genes that are not evaluated leave aupr_corrected unchanged. A gene that is not a row of one of the matrices (e.g. a knocked-out gene left without any interaction) is not evaluated with that matrix; this also changes the gene set share that aupr_corrected subtracts.
#'
#' @usage
#' compare_ligand_target_matrices(ligand_target_matrix_reference, ligand_target_matrix_alternative, geneset, background_expressed_genes, potential_ligands, genes_oi = NULL)
#'
#' @param ligand_target_matrix_reference The reference ligand-target matrix (ligands in columns).
#' @param ligand_target_matrix_alternative The ligand-target matrix to compare with the reference (ligands in columns).
#' @inheritParams predict_ligand_activities
#' @param genes_oi Character vector of genes whose per-ligand scores and ranks are returned in $gene_changes. Default: NULL, the evaluated genes whose score differs between the matrices for at least one ligand, plus the genes that are evaluated with only one of the matrices.
#'
#' @return A list with two tibbles.\cr
#' $ligand_changes, one row per ligand: aupr_corrected_reference and aupr_corrected_alternative (as in \code{predict_ligand_activities}); delta_aupr_corrected (alternative - reference); rank_reference and rank_alternative (rank of the ligand by aupr_corrected among the potential ligands, 1 = highest activity; tied ligands share their average rank); n_genes_changed (number of genes evaluated with both matrices whose regulatory potential differs); spearman (Spearman correlation of the ligand's regulatory potential scores in both matrices over these genes; exactly 1 when the gene order is the same; NA when only one of the two columns is constant).\cr
#' $gene_changes, one row per ligand and gene of genes_oi: in_geneset; score_reference and score_alternative (regulatory potential; NA when the gene is not a row of the matrix); rank_reference and rank_alternative (rank among the evaluated genes, 1 = highest score; tied genes get the last position of their tie block, which is where the step-wise AUPR counts them; NA when the gene is not evaluated).
#'
#' @examples
#' \dontrun{
#' comparison = compare_ligand_target_matrices(ligand_target_matrix_v1, ligand_target_matrix_v2, geneset_oi, background_expressed_genes, potential_ligands)
#' comparison$ligand_changes %>% arrange(delta_aupr_corrected)
#' make_ligand_activity_change_plot(comparison$ligand_changes, reference_name = "v1", alternative_name = "v2")
#' }
#'
#' @export
#'
compare_ligand_target_matrices = function(ligand_target_matrix_reference, ligand_target_matrix_alternative, geneset, background_expressed_genes, potential_ligands, genes_oi = NULL){
  # input check
  if (!is.matrix(ligand_target_matrix_reference) | !is.matrix(ligand_target_matrix_alternative))
    stop("ligand_target_matrix_reference and ligand_target_matrix_alternative must be matrices")
  if (!is.character(geneset) | !is.character(background_expressed_genes) | !is.character(potential_ligands))
    stop("geneset, background_expressed_genes and potential_ligands must be character vectors")
  if (!all(potential_ligands %in% colnames(ligand_target_matrix_reference)) | !all(potential_ligands %in% colnames(ligand_target_matrix_alternative)))
    stop("All potential_ligands must be columns of both ligand-target matrices")
  if (!is.null(genes_oi) && !is.character(genes_oi))
    stop("genes_oi must be NULL or a character vector")

  requireNamespace("dplyr")

  matrices = list(reference = ligand_target_matrix_reference, alternative = ligand_target_matrix_alternative)

  # Ligand activities exactly as in the main workflow, ranked as in the vignettes
  activities = lapply(matrices, function(ligand_target_matrix){
    predict_ligand_activities(geneset, background_expressed_genes, ligand_target_matrix, potential_ligands) %>%
      mutate(rank = rank(desc(aupr_corrected)))
  })

  # Evaluated genes: background and gene set genes that are rows of the matrix (each gene counted once)
  universe = unique(c(background_expressed_genes, geneset))
  evaluated = lapply(matrices, function(ligand_target_matrix) universe[universe %in% rownames(ligand_target_matrix)])
  evaluated_both = intersect(evaluated$reference, evaluated$alternative)
  if (!setequal(evaluated$reference, evaluated$alternative))
    warning("The evaluated genes differ between the matrices. Only in the reference: ",
            paste(setdiff(evaluated$reference, evaluated$alternative), collapse = ", "), ". Only in the alternative: ",
            paste(setdiff(evaluated$alternative, evaluated$reference), collapse = ", "), ".")

  # Score changes per ligand, over the genes evaluated with both matrices
  scores_reference = ligand_target_matrix_reference[evaluated_both, potential_ligands, drop = FALSE]
  scores_alternative = ligand_target_matrix_alternative[evaluated_both, potential_ligands, drop = FALSE]
  changed = scores_reference != scores_alternative
  # Spearman correlation = Pearson correlation of the ranks (ties get their average rank)
  spearman = sapply(potential_ligands, function(ligand){
    ranks_reference = rank(scores_reference[, ligand])
    ranks_alternative = rank(scores_alternative[, ligand])
    # Identical ranks mean the same gene order: report exactly 1 instead of a value that is off by rounding error
    if (identical(ranks_reference, ranks_alternative))
      return(1)
    # suppressWarnings: cor() warns and returns NA when one of the columns is constant (e.g. all zero)
    suppressWarnings(cor(ranks_reference, ranks_alternative))
  })

  ligand_changes = activities$reference %>%
    select(test_ligand, aupr_corrected_reference = aupr_corrected, rank_reference = rank) %>%
    inner_join(activities$alternative %>% select(test_ligand, aupr_corrected_alternative = aupr_corrected, rank_alternative = rank), by = "test_ligand") %>%
    # unname(): colSums() and sapply() return vectors named by ligand
    mutate(delta_aupr_corrected = aupr_corrected_alternative - aupr_corrected_reference,
           n_genes_changed = unname(colSums(changed)[test_ligand]),
           spearman = unname(spearman[test_ligand])) %>%
    select(test_ligand, aupr_corrected_reference, aupr_corrected_alternative, delta_aupr_corrected,
           rank_reference, rank_alternative, n_genes_changed, spearman)

  # Default: genes whose score changed, plus genes evaluated with only one of the matrices
  if (is.null(genes_oi))
    genes_oi = c(evaluated_both[rowSums(changed) > 0],
                 setdiff(union(evaluated$reference, evaluated$alternative), evaluated_both))

  # Per matrix: score and rank of the genes of interest for every ligand. Ranks are taken among the evaluated
  # genes; ties.method = "max" puts tied genes at the end of their tie block, which is where the step-wise
  # AUPR counts them
  gene_tables = lapply(names(matrices), function(name){
    ligand_target_matrix = matrices[[name]]
    ranks = apply(ligand_target_matrix[evaluated[[name]], potential_ligands, drop = FALSE], 2,
                  function(scores) rank(-scores, ties.method = "max"))
    # apply() drops the dimensions when only one gene is evaluated
    ranks = matrix(ranks, ncol = length(potential_ligands), dimnames = list(evaluated[[name]], potential_ligands))
    # Indexing a matrix with a two-column (row, column) matrix returns one value per pair; match() gives NA for
    # genes that are not rows, and those pairs return NA
    expand_grid(test_ligand = potential_ligands, gene = genes_oi) %>%
      mutate(score = ligand_target_matrix[cbind(match(gene, rownames(ligand_target_matrix)), match(test_ligand, colnames(ligand_target_matrix)))],
             rank = ranks[cbind(match(gene, rownames(ranks)), match(test_ligand, colnames(ranks)))]) %>%
      rename_with(~paste0(.x, "_", name), c(score, rank))
  })
  gene_changes = inner_join(gene_tables[[1]], gene_tables[[2]], by = c("test_ligand", "gene")) %>%
    mutate(in_geneset = gene %in% geneset) %>%
    select(test_ligand, gene, in_geneset, score_reference, score_alternative, rank_reference, rank_alternative)

  return(list(ligand_changes = ligand_changes, gene_changes = gene_changes))
}
#' @title Assess how knocking out a gene in data sources changes the prior model and the ligand activities
#'
#' @description \code{assess_gene_knockout} Build the ligand-target matrix twice from the same source networks, data source weights and hyperparameters: once from the complete networks (reference model) and once after knocking out a gene in selected data sources (see \code{knockout_gene_networks}). Then compare the regulatory potential scores and ligand activities of both models (see \code{compare_ligand_target_matrices}). Each model construction takes a few minutes for a few hundred ligands with the NicheNet v2 networks.
#'
#' @usage
#' assess_gene_knockout(gene, lr_network, sig_network, gr_network, source_weights_df, geneset, background_expressed_genes, potential_ligands, lr_sig_hub, gr_hub, ltf_cutoff, damping_factor, algorithm = "PPR", correct_topology = FALSE, sources = NULL, edges = "all", ligand_target_matrix_reference = NULL, secondary_targets = FALSE, remove_direct_links = "no")
#'
#' @inheritParams knockout_gene_networks
#' @inheritParams construct_weighted_networks
#' @inheritParams predict_ligand_activities
#' @inheritParams add_hyperparameters_parameter_settings
#' @inheritParams construct_ligand_target_matrix
#' @param ligand_target_matrix_reference Optional: the reference ligand-target matrix, built from the same networks, data source weights and hyperparameters (e.g. $ligand_target_matrix_reference of an earlier call). Saves one model construction per knock-out. Default: NULL, the reference model is built.
#'
#' @return A list with the elements $removed_edges (see \code{knockout_gene_networks}), $ligand_target_matrix_reference, $ligand_target_matrix_knockout, and $ligand_changes and $gene_changes (see \code{compare_ligand_target_matrices}; $gene_changes contains the knocked-out gene(s)).
#'
#' @examples
#' \dontrun{
#' library(dplyr)
#' lr_network = readRDS(url("https://zenodo.org/record/7074291/files/lr_network_mouse_21122021.rds"))
#' sig_network = readRDS(url("https://zenodo.org/record/7074291/files/signaling_network_mouse_21122021.rds"))
#' gr_network = readRDS(url("https://zenodo.org/record/7074291/files/gr_network_mouse_21122021.rds"))
#' # the data source weights and hyperparameters of the NicheNet v2 model
#' source_weights = optimized_source_weights_df %>% select(source, weight = avg_weight)
#' hyperparameters = setNames(hyperparameter_list$avg_weight, hyperparameter_list$parameter)
#' knockout = assess_gene_knockout("Irf7", lr_network, sig_network, gr_network, source_weights,
#'                                 geneset_oi, background_expressed_genes, potential_ligands,
#'                                 lr_sig_hub = hyperparameters[["lr_sig_hub"]], gr_hub = hyperparameters[["gr_hub"]],
#'                                 ltf_cutoff = hyperparameters[["ltf_cutoff"]], damping_factor = hyperparameters[["damping_factor"]],
#'                                 sources = "KnockTF", edges = "target")
#' knockout$ligand_changes %>% arrange(delta_aupr_corrected)
#' # a second knock-out, reusing the reference model
#' knockout_stat1 = assess_gene_knockout("Stat1", lr_network, sig_network, gr_network, source_weights,
#'                                       geneset_oi, background_expressed_genes, potential_ligands,
#'                                       lr_sig_hub = hyperparameters[["lr_sig_hub"]], gr_hub = hyperparameters[["gr_hub"]],
#'                                       ltf_cutoff = hyperparameters[["ltf_cutoff"]], damping_factor = hyperparameters[["damping_factor"]],
#'                                       edges = "all", ligand_target_matrix_reference = knockout$ligand_target_matrix_reference)
#' }
#'
#' @export
#'
assess_gene_knockout = function(gene, lr_network, sig_network, gr_network, source_weights_df, geneset, background_expressed_genes, potential_ligands, lr_sig_hub, gr_hub, ltf_cutoff, damping_factor, algorithm = "PPR", correct_topology = FALSE, sources = NULL, edges = "all", ligand_target_matrix_reference = NULL, secondary_targets = FALSE, remove_direct_links = "no"){
  # input check (knockout_gene_networks checks the networks, gene, sources and edges; add_hyperparameters_parameter_settings
  # checks the hyperparameters)
  if (!is.data.frame(source_weights_df) || !all(c("source", "weight") %in% colnames(source_weights_df)))
    stop("source_weights_df must be a data frame or tibble with the columns source and weight")
  if (!is.character(potential_ligands))
    stop("potential_ligands must be a character vector")
  if (!is.null(ligand_target_matrix_reference) && !is.matrix(ligand_target_matrix_reference))
    stop("ligand_target_matrix_reference must be NULL or a matrix")

  requireNamespace("dplyr")

  knockout = knockout_gene_networks(gene, lr_network, sig_network, gr_network, sources = sources, edges = edges)

  # A ligand without any interaction left is no node of the model, and its ligand-target scores cannot be
  # computed (personalized PageRank then stops with an uninformative igraph error). Only data sources with a
  # positive weight end up in the model.
  model_sources = source_weights_df$source[source_weights_df$weight > 0]
  # Genes of the knocked-out networks, per network (binding the networks would copy millions of rows)
  model_genes = unique(unlist(lapply(knockout[c("lr_network", "sig_network", "gr_network")], function(network){
    in_model = network$source %in% model_sources
    c(network$from[in_model], network$to[in_model])
  }), use.names = FALSE))
  if (!all(potential_ligands %in% model_genes))
    stop("After the knock-out, these potential ligands have no interactions left in the weighted data sources: ",
         paste(setdiff(potential_ligands, model_genes), collapse = ", "), ". Remove them from potential_ligands.")

  # One parameter setting for both models, so that the knock-out is the only difference between them
  parameters_setting = list(model_name = "gene_knockout",
                            source_weights = setNames(source_weights_df$weight, source_weights_df$source)) %>%
    add_hyperparameters_parameter_settings(lr_sig_hub = lr_sig_hub, gr_hub = gr_hub, ltf_cutoff = ltf_cutoff,
                                           algorithm = algorithm, damping_factor = damping_factor, correct_topology = correct_topology)

  if (is.null(ligand_target_matrix_reference))
    ligand_target_matrix_reference = construct_model(parameters_setting, lr_network, sig_network, gr_network, as.list(potential_ligands),
                                                     secondary_targets = secondary_targets, remove_direct_links = remove_direct_links)$model
  ligand_target_matrix_knockout = construct_model(parameters_setting, knockout$lr_network, knockout$sig_network, knockout$gr_network, as.list(potential_ligands),
                                                  secondary_targets = secondary_targets, remove_direct_links = remove_direct_links)$model

  comparison = compare_ligand_target_matrices(ligand_target_matrix_reference, ligand_target_matrix_knockout, geneset, background_expressed_genes,
                                              potential_ligands, genes_oi = gene)

  return(list(removed_edges = knockout$removed_edges,
              ligand_target_matrix_reference = ligand_target_matrix_reference,
              ligand_target_matrix_knockout = ligand_target_matrix_knockout,
              ligand_changes = comparison$ligand_changes,
              gene_changes = comparison$gene_changes))
}
#' @title Plot the change in ligand activity between two ligand-target matrices
#'
#' @description \code{make_ligand_activity_change_plot} Scatter plot of the change in aupr_corrected of every ligand (alternative - reference), against the ligand's activity in the reference model (\code{x_axis = "activity"}) or against how much the ligand's order of the evaluated genes changed (\code{x_axis = "gene_order"}: 1 - Spearman correlation, log scale). Ligands in the top \code{top_n} of either model are highlighted, and the ligands with the largest change are labelled with their rank in both models. Ligands with exactly the same activities (e.g. paralogs with identical ligand-target columns) share one label. Labels avoid the points when the ggrepel package is installed.
#'
#' @usage
#' make_ligand_activity_change_plot(ligand_changes, x_axis = "activity", top_n = 30, n_labels = 10, reference_name = "reference", alternative_name = "alternative")
#'
#' @param ligand_changes The $ligand_changes tibble of \code{compare_ligand_target_matrices} or \code{assess_gene_knockout}.
#' @param x_axis "activity" (default): the ligand's aupr_corrected in the reference model. "gene_order": 1 - the Spearman correlation of the ligand's regulatory potential scores in both models (0 = same gene order); ligands whose gene order did not change cannot be shown on the log scale and are counted in the caption.
#' @param top_n The number of top-ranked ligands to highlight (e.g. the number of ligands used downstream). Default: 30.
#' @param n_labels The number of points with the largest absolute change to label. Default: 10.
#' @param reference_name Name of the reference model, used in the title and axis labels. Default: "reference".
#' @param alternative_name Name of the alternative model, used in the title and axis labels. Default: "alternative".
#'
#' @return A ggplot object. Save it at high resolution with e.g. \code{ggplot2::ggsave("activity_change.png", plot, width = 9, height = 7, dpi = 300)}.
#'
#' @examples
#' \dontrun{
#' make_ligand_activity_change_plot(knockout$ligand_changes, alternative_name = "Irf7 knock-out")
#' make_ligand_activity_change_plot(knockout$ligand_changes, x_axis = "gene_order", alternative_name = "Irf7 knock-out")
#' }
#'
#' @export
#'
make_ligand_activity_change_plot = function(ligand_changes, x_axis = "activity", top_n = 30, n_labels = 10, reference_name = "reference", alternative_name = "alternative"){
  # input check
  required_columns = c("test_ligand", "aupr_corrected_reference", "delta_aupr_corrected", "rank_reference", "rank_alternative", "spearman")
  if (!is.data.frame(ligand_changes) || !all(required_columns %in% colnames(ligand_changes)))
    stop("ligand_changes must be the $ligand_changes tibble of compare_ligand_target_matrices or assess_gene_knockout")
  if (length(x_axis) != 1 || !x_axis %in% c("activity", "gene_order"))
    stop("x_axis must be 'activity' or 'gene_order'")
  if (!is.numeric(top_n) | length(top_n) != 1 | !is.numeric(n_labels) | length(n_labels) != 1)
    stop("top_n and n_labels must be single numbers")
  if (!is.character(reference_name) | !is.character(alternative_name))
    stop("reference_name and alternative_name must be character strings")

  requireNamespace("dplyr")
  requireNamespace("ggplot2")

  colors = diagnostics_plot_colors()
  top_label = paste0("Top-", top_n, " ligand in either model")
  plot_data = ligand_changes %>%
    mutate(group = factor(ifelse(rank_reference <= top_n | rank_alternative <= top_n, top_label, "Other ligand"),
                          levels = c(top_label, "Other ligand")),
           x = if (x_axis == "activity") aupr_corrected_reference else 1 - spearman)

  # On the log scale only ligands whose gene order changed (1 - Spearman > 0) can be shown; activities can be
  # zero or negative and are all shown
  not_shown = plot_data %>% filter(is.na(x) | (x_axis == "gene_order" & x <= 0))
  plot_data = plot_data %>% filter(!is.na(x), x_axis == "activity" | x > 0)

  # Ligands at exactly the same point (e.g. paralogs with identical ligand-target columns) share one label; the
  # n_labels points with the largest absolute change are labelled, with the ligands' rank in both models
  labelled_points = plot_data %>% filter(delta_aupr_corrected != 0) %>%
    group_by(x, delta_aupr_corrected) %>%
    summarise(label = paste0(paste(sort(test_ligand), collapse = ", "), " (", format_ligand_rank(rank_reference[1]), " \u2192 ",
                             format_ligand_rank(rank_alternative[1]), ")"),
              label_ligand = test_ligand[1], .groups = "drop") %>%
    slice_max(abs(delta_aupr_corrected), n = n_labels, with_ties = FALSE)
  # One row per point carries the label; the other rows get "" so that ggrepel keeps labels away from them too
  plot_data = plot_data %>%
    left_join(labelled_points %>% select(label_ligand, label), by = c("test_ligand" = "label_ligand")) %>%
    mutate(label = ifelse(is.na(label), "", label))

  n_changed = sum(ligand_changes$delta_aupr_corrected != 0)
  n_top_reference = sum(ligand_changes$rank_reference <= top_n)
  n_top_kept = sum(ligand_changes$rank_reference <= top_n & ligand_changes$rank_alternative <= top_n)
  subtitle = paste0("Each point is one of ", nrow(ligand_changes), " potential ligands. aupr_corrected changed for ", n_changed,
                    " of them (median ", format_change(median(ligand_changes$delta_aupr_corrected)), ", range ",
                    format_change(min(ligand_changes$delta_aupr_corrected)), " to ", format_change(max(ligand_changes$delta_aupr_corrected)),
                    "). ", n_top_kept, " of the ", n_top_reference, " top-", top_n, " ligands of the ", reference_name,
                    " model stay in the top ", top_n, ".")
  caption = paste0("Labels: the ", nrow(labelled_points), " points with the largest change; the numbers are the ligand's rank in the ",
                   reference_name, " \u2192 ", alternative_name, " model. aupr_corrected only depends on how a ligand's regulatory ",
                   "potential orders the gene set genes relative to the background genes: score changes that leave this order intact ",
                   "do not change it.")
  if (x_axis == "gene_order" & nrow(not_shown) > 0)
    caption = paste0(caption, " Not shown: ", nrow(not_shown), " ligands whose gene order did not change (1 - Spearman = 0 or undefined)",
                     ifelse(any(not_shown$delta_aupr_corrected != 0),
                            paste0("; their aupr_corrected changed by ", format_change(min(not_shown$delta_aupr_corrected)), " to ",
                                   format_change(max(not_shown$delta_aupr_corrected)), ", e.g. because genes left the evaluation."),
                            "; their aupr_corrected did not change."))

  plot_object = ggplot(plot_data, aes(x = x, y = delta_aupr_corrected)) +
    # Zero line: no change in activity
    geom_hline(yintercept = 0, colour = colors$axis, linewidth = 0.5) +
    annotate("text", x = Inf, y = 0, label = "no change", hjust = 1.05, vjust = -0.6, size = 3.2, colour = colors$text_secondary)

  # The activity of the last top-n ligand of the reference model marks where the prioritized ligands start
  if (x_axis == "activity" & n_top_reference > 0){
    cutoff = min(ligand_changes$aupr_corrected_reference[ligand_changes$rank_reference <= top_n])
    plot_object = plot_object +
      geom_vline(xintercept = cutoff, colour = colors$axis, linewidth = 0.5) +
      annotate("text", x = cutoff, y = Inf, label = paste0("top-", top_n, " cut-off\n(", reference_name, ")"),
               hjust = -0.05, vjust = 1.3, size = 3.2, colour = colors$text_secondary, lineheight = 0.9)
  }

  plot_object = plot_object +
    # Other ligands first, so that the highlighted ligands are drawn on top; the white outline keeps overlapping points apart
    geom_point(data = plot_data %>% filter(group == "Other ligand"), aes(fill = group), shape = 21, size = 2.2, stroke = 0.35, colour = "white", alpha = 0.75) +
    geom_point(data = plot_data %>% filter(group == top_label), aes(fill = group), shape = 21, size = 2.6, stroke = 0.35, colour = "white")

  if (requireNamespace("ggrepel", quietly = TRUE)) {
    # ggrepel places each label near its point, away from all points and other labels, with a leader line
    plot_object = plot_object +
      ggrepel::geom_text_repel(aes(label = label), size = 3.1, colour = colors$text_primary, segment.colour = colors$text_secondary,
                               segment.size = 0.3, min.segment.length = 0, box.padding = 0.6, point.padding = 0.25,
                               force = 3, max.time = 3, max.iter = 100000, max.overlaps = Inf)
  } else {
    # Without ggrepel: labels in an aligned column beside the labelled points, connected by leader lines
    labels = place_point_labels(plot_data %>% filter(label != ""), x_range = range(plot_data$x),
                                y_range = range(c(plot_data$delta_aupr_corrected, 0)), log_x = x_axis == "gene_order")
    plot_object = plot_object +
      geom_segment(data = labels, aes(xend = label_x, yend = label_y), colour = colors$text_secondary, linewidth = 0.3) +
      geom_text(data = labels, aes(x = label_x, y = label_y, label = label, hjust = label_hjust), size = 3.1, colour = colors$text_primary)
  }

  plot_object = plot_object +
    scale_fill_manual(values = setNames(c(colors$accent, colors$context), c(top_label, "Other ligand")), name = NULL, drop = FALSE) +
    scale_y_continuous(expand = expansion(mult = 0.08)) +
    labs(title = paste0("How the ", alternative_name, " model changes the activity of each ligand"),
         subtitle = wrap_plot_text(subtitle, 115),
         caption = wrap_plot_text(caption, 140),
         x = if (x_axis == "activity") paste0("Ligand activity in the ", reference_name, " model (aupr_corrected)") else
           "Change in the ligand's order of the evaluated genes: 1 - Spearman correlation of its regulatory potential (log scale)",
         y = paste0("Change in ligand activity\n(\u0394 aupr_corrected, ", alternative_name, " \u2212 ", reference_name, ")")) +
    diagnostics_plot_theme()

  if (x_axis == "gene_order"){
    # Powers of ten as breaks, labelled 10^k
    exponents = log_axis_exponents(range(plot_data$x))
    plot_object = plot_object + scale_x_log10(breaks = 10^exponents, labels = parse(text = paste0("10^", exponents)))
  }
  plot_object
}
#' @title Plot the rank shifts of the top-ranked ligands between two ligand-target matrices
#'
#' @description \code{make_ligand_rank_change_plot} Slope chart of the ranks of the top-ranked ligands in the reference and the alternative model. Lines connect the ranks of each ligand; ligands that enter or leave the top \code{top_n} are highlighted, and ligands outside the top \code{top_n} in one of the models are listed below a line, with their rank.
#'
#' @usage
#' make_ligand_rank_change_plot(ligand_changes, top_n = 30, reference_name = "reference", alternative_name = "alternative")
#'
#' @inheritParams make_ligand_activity_change_plot
#' @param top_n The number of top-ranked ligands to show (e.g. the number of ligands used downstream). Default: 30.
#'
#' @return A ggplot object. Save it at high resolution with e.g. \code{ggplot2::ggsave("rank_change.png", plot, width = 8, height = 10, dpi = 300)}.
#'
#' @examples
#' \dontrun{
#' make_ligand_rank_change_plot(knockout$ligand_changes, top_n = 30, alternative_name = "Irf7 knock-out")
#' }
#'
#' @export
#'
make_ligand_rank_change_plot = function(ligand_changes, top_n = 30, reference_name = "reference", alternative_name = "alternative"){
  # input check
  required_columns = c("test_ligand", "rank_reference", "rank_alternative")
  if (!is.data.frame(ligand_changes) || !all(required_columns %in% colnames(ligand_changes)))
    stop("ligand_changes must be the $ligand_changes tibble of compare_ligand_target_matrices or assess_gene_knockout")
  if (!is.numeric(top_n) | length(top_n) != 1)
    stop("top_n must be a single number")
  if (!is.character(reference_name) | !is.character(alternative_name))
    stop("reference_name and alternative_name must be character strings")

  requireNamespace("dplyr")
  requireNamespace("ggplot2")

  colors = diagnostics_plot_colors()
  shown = ligand_changes %>% filter(rank_reference <= top_n | rank_alternative <= top_n)
  if (nrow(shown) == 0)
    stop("No ligand has a rank of top_n or better")

  status_levels = c(paste0("Entered the top ", top_n), paste0("Left the top ", top_n), paste0("Stayed in the top ", top_n))
  shown = shown %>%
    mutate(status = case_when(rank_reference > top_n ~ status_levels[1],
                              rank_alternative > top_n ~ status_levels[2],
                              TRUE ~ status_levels[3]))
  counts = table(factor(shown$status, levels = status_levels))
  # Legend entries carry the counts
  status_labels = paste0(status_levels, " (", counts, ")")
  shown = shown %>% mutate(status = factor(status, levels = status_levels, labels = status_labels))

  # Vertical positions per model: the top-n ligands in rank order (each ligand its own row, also when tied), then,
  # below a separating line, the ligands outside the top n in that model, in rank order
  n_top_rows = max(sum(shown$rank_reference <= top_n), sum(shown$rank_alternative <= top_n))
  separator_y = n_top_rows + 0.75
  position = function(ligand_rank){
    inside = ligand_rank <= top_n
    # ties.method = "first" keeps the current (alphabetical) order for tied ligands
    order_inside = rank(ifelse(inside, ligand_rank, Inf), ties.method = "first")
    order_outside = rank(ifelse(inside, Inf, ligand_rank), ties.method = "first")
    ifelse(inside, order_inside, separator_y + 0.75 + order_outside - 1)
  }
  shown = shown %>% arrange(test_ligand) %>%
    mutate(y_reference = position(rank_reference), y_alternative = position(rank_alternative))

  # Model names as column headers above the points, wrapped to a few lines; on the reversed y axis smaller values are higher
  x_reference = 1
  x_alternative = 2
  headers = tibble(x = c(x_reference, x_alternative),
                   label = c(wrap_plot_text(reference_name, 22), wrap_plot_text(alternative_name, 22)))
  header_lines = max(lengths(strsplit(headers$label, "\n")))

  plot_object = ggplot(shown) +
    geom_segment(aes(x = x_reference, xend = x_alternative, y = y_reference, yend = y_alternative, colour = status), linewidth = 0.7) +
    geom_point(aes(x = x_reference, y = y_reference, fill = status), shape = 21, size = 2.4, stroke = 0.4, colour = "white") +
    geom_point(aes(x = x_alternative, y = y_alternative, fill = status), shape = 21, size = 2.4, stroke = 0.4, colour = "white") +
    # Rank and ligand name on both sides, in text colour
    geom_text(aes(x = x_reference - 0.06, y = y_reference, label = format_ligand_rank(rank_reference)), hjust = 1, size = 3.1, colour = colors$text_secondary) +
    geom_text(aes(x = x_reference - 0.17, y = y_reference, label = test_ligand), hjust = 1, size = 3.3, colour = colors$text_primary) +
    geom_text(aes(x = x_alternative + 0.06, y = y_alternative, label = format_ligand_rank(rank_alternative)), hjust = 0, size = 3.1, colour = colors$text_secondary) +
    geom_text(aes(x = x_alternative + 0.17, y = y_alternative, label = test_ligand), hjust = 0, size = 3.3, colour = colors$text_primary) +
    geom_text(data = headers, aes(x = x, y = 0, label = label), vjust = 0, size = 3.5, fontface = "bold", colour = colors$text_primary, lineheight = 0.9)

  # Separating line between the top-n ligands and the ligands outside the top n
  if (any(c(shown$y_reference, shown$y_alternative) > separator_y))
    plot_object = plot_object +
      annotate("segment", x = x_reference - 0.6, xend = x_alternative + 0.6, y = separator_y, yend = separator_y, colour = colors$axis, linewidth = 0.5)

  status_colors = setNames(c(colors$increase, colors$decrease, colors$context), status_labels)
  plot_object +
    scale_colour_manual(values = status_colors, name = NULL, drop = FALSE) +
    scale_fill_manual(values = status_colors, name = NULL, drop = FALSE) +
    scale_y_reverse(expand = expansion(add = 0.6)) +
    # Room above the first row for the column headers
    expand_limits(y = -0.9 * header_lines) +
    scale_x_continuous(limits = c(x_reference - 0.75, x_alternative + 0.75)) +
    labs(title = paste0("Top-", top_n, " ligands: ", reference_name, " vs ", alternative_name, " model"),
         subtitle = wrap_plot_text(paste0(counts[[3]], " ligands stay in the top ", top_n, ", ", counts[[1]], " enter and ", counts[[2]],
                                          " leave. Lines connect each ligand's rank in both models."), 90),
         caption = wrap_plot_text(paste0("Ligands are ranked by aupr_corrected among the ", nrow(ligand_changes), " potential ligands ",
                                         "(1 = highest activity; tied ligands share their average rank). The numbers next to the names are ",
                                         "the ranks. Ligands below the grey line are outside the top ", top_n, " in that model."), 100)) +
    diagnostics_plot_theme() +
    theme(axis.text = element_blank(), axis.title = element_blank(), axis.line = element_blank(),
          axis.ticks = element_blank(), panel.grid.major = element_blank())
}
# Colours of the diagnostics plots (the "dataviz" reference palette; blue and red pass the colour-vision-deficiency checks)
diagnostics_plot_colors = function(){
  list(accent = "#2a78d6", increase = "#2a78d6", decrease = "#e34948", context = "#898781",
       text_primary = "#0b0b0b", text_secondary = "#52514e", axis = "#c3c2b7", grid = "#e1e0d9")
}
# Shared theme of the diagnostics plots: hairline grid, readable text and a left-aligned title block
diagnostics_plot_theme = function(){
  colors = diagnostics_plot_colors()
  theme_minimal(base_size = 11) +
    theme(plot.background = element_rect(fill = "white", colour = NA),
          panel.grid.minor = element_blank(),
          panel.grid.major = element_line(colour = colors$grid, linewidth = 0.3),
          axis.line = element_line(colour = colors$axis, linewidth = 0.3),
          axis.text = element_text(colour = colors$text_secondary, size = 9.5),
          axis.title = element_text(colour = colors$text_primary, size = 10.5),
          plot.title = element_text(colour = colors$text_primary, face = "bold", size = 13.5),
          plot.subtitle = element_text(colour = colors$text_secondary, size = 10.5, margin = margin(b = 8)),
          plot.caption = element_text(colour = colors$text_secondary, size = 8.5, hjust = 0, margin = margin(t = 10)),
          plot.title.position = "plot",
          plot.caption.position = "plot",
          legend.position = "top",
          legend.justification = "left",
          legend.text = element_text(colour = colors$text_primary, size = 10),
          plot.margin = margin(12, 16, 10, 12))
}
# Ranks print as integers, average ranks of tied ligands with one decimal
format_ligand_rank = function(rank){
  ifelse(rank == round(rank), sprintf("%d", as.integer(round(rank))), sprintf("%.1f", rank))
}
# Changes print with two significant digits (keeping trailing zeros, e.g. -0.10) and an explicit sign
format_change = function(change){
  ifelse(change == 0, "0", paste0(ifelse(change > 0, "+", ""), formatC(change, digits = 2, format = "fg", flag = "#")))
}
# Wrap long titles, subtitles and captions into lines of at most 'width' characters
wrap_plot_text = function(text, width){
  paste(strwrap(text, width = width), collapse = "\n")
}
# Integer powers of ten covering a positive range, thinned to at most 7 breaks
log_axis_exponents = function(value_range){
  exponents = seq(floor(log10(value_range[1])), ceiling(log10(value_range[2])))
  exponents[seq(1, length(exponents), by = ceiling(length(exponents) / 7))]
}
# Fallback label placement when ggrepel is not installed: per side of the plot, the labels form an aligned column
# next to the labelled points (labels of points in the left part go right, of points in the right part go left),
# spread vertically to a minimum gap, and are connected to their point by a leader line
place_point_labels = function(labels, x_range, y_range, log_x = FALSE){
  if (nrow(labels) == 0)
    return(labels %>% mutate(label_x = numeric(0), label_y = numeric(0), label_hjust = numeric(0)))
  # Work in the scale in which the axis is drawn
  to_axis = if (log_x) log10 else identity
  from_axis = if (log_x) function(v) 10^v else identity
  x_axis_range = to_axis(x_range)
  x_width = max(diff(x_axis_range), 1e-12)
  y_height = max(diff(y_range), 1e-12)
  labels = labels %>%
    mutate(x_axis = to_axis(x),
           side = ifelse(x_axis <= x_axis_range[1] + 0.6 * x_width, "right", "left"))
  # One column per side, just beyond the outermost labelled point of that side
  column_x = c(right = suppressWarnings(max(labels$x_axis[labels$side == "right"])) + 0.05 * x_width,
               left = suppressWarnings(min(labels$x_axis[labels$side == "left"])) - 0.05 * x_width)
  labels = labels %>%
    mutate(label_x = from_axis(column_x[side]),
           label_hjust = ifelse(side == "right", 0, 1),
           label_y = delta_aupr_corrected)
  for (s in c("left", "right")){
    on_side = which(labels$side == s)
    if (length(on_side) > 1)
      labels$label_y[on_side] = spread_label_positions(labels$label_y[on_side], 0.055 * y_height, y_range)
  }
  labels %>% select(-x_axis, -side)
}
# Spread positions so that neighbours are at least min_gap apart, keeping them inside the plotted range
spread_label_positions = function(y, min_gap, y_range){
  ord = order(y)
  spread = y[ord]
  # Push each position up until it is min_gap above its lower neighbour
  for (i in seq_along(spread)[-1])
    spread[i] = max(spread[i], spread[i - 1] + min_gap)
  # If that pushed the top label out of the range, shift everything down and repeat from the top
  overflow = spread[length(spread)] - y_range[2]
  if (overflow > 0){
    spread = spread - overflow
    for (i in rev(seq_along(spread))[-1])
      spread[i] = min(spread[i], spread[i + 1] - min_gap)
  }
  y[ord] = spread
  y
}
