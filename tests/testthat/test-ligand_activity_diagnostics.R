context("Ligand activity diagnostics")

# Toy prior model: ligands L1, L2 -> receptors R1, R2 -> signaling node S -> regulators T1, T2 -> target genes G1-G6.
# The edge T1 -> G3 is supported by two gene regulatory sources (gr_a and gr_b).
toy_networks = function(){
  list(lr = tibble(from = c("L1", "L2"), to = c("R1", "R2"), source = "lr_src"),
       sig = tibble(from = c("R1", "R2", "R1", "S"), to = c("T1", "T2", "S", "T2"), source = c("sig_a", "sig_a", "sig_b", "sig_b")),
       gr = tibble(from = c("T1", "T1", "T1", "T2", "T2", "T2", "T1", "T2", "T1"),
                   to = c("G1", "G2", "G3", "G3", "G4", "G5", "G6", "G6", "G3"),
                   source = c("gr_a", "gr_a", "gr_a", "gr_a", "gr_a", "gr_a", "gr_b", "gr_b", "gr_b")))
}
toy_weights = tibble(source = c("lr_src", "sig_a", "sig_b", "gr_a", "gr_b"), weight = c(1, 1, 0.5, 1, 0.5))

test_that("knockout_gene_networks removes the requested interactions", {
  networks = toy_networks()

  # "target": only gene regulatory interactions pointing to G3, and only those of gr_a
  knockout = knockout_gene_networks("G3", networks$lr, networks$sig, networks$gr, sources = "gr_a", edges = "target")
  expect_equal(knockout$removed_edges, tibble(network = "gr", from = c("T1", "T2"), to = "G3", source = "gr_a"))
  expect_equal(knockout$gr_network, networks$gr[-c(3, 4), ])
  expect_equal(knockout$lr_network, networks$lr)
  expect_equal(knockout$sig_network, networks$sig)

  # "incoming" in all sources: T2 has incoming interactions only in the signaling network
  knockout = knockout_gene_networks("T2", networks$lr, networks$sig, networks$gr, edges = "incoming")
  expect_equal(knockout$removed_edges, tibble(network = "sig", from = c("R2", "S"), to = "T2", source = c("sig_a", "sig_b")))
  expect_equal(knockout$gr_network, networks$gr)

  # "target" ignores signaling interactions, so for T2 there is nothing to remove
  # "<-": inside a function call "=" would name an argument instead of assigning
  expect_warning(knockout <- knockout_gene_networks("T2", networks$lr, networks$sig, networks$gr, edges = "target"), "unchanged")
  expect_equal(nrow(knockout$removed_edges), 0)
  expect_equal(knockout$sig_network, networks$sig)

  # "all" in one source: the outgoing gene regulatory interactions of T2 in gr_a
  knockout = knockout_gene_networks("T2", networks$lr, networks$sig, networks$gr, sources = "gr_a", edges = "all")
  expect_equal(knockout$removed_edges, tibble(network = "gr", from = "T2", to = c("G3", "G4", "G5"), source = "gr_a"))

  # "all" in all sources: every interaction of T2
  knockout = knockout_gene_networks("T2", networks$lr, networks$sig, networks$gr, edges = "all")
  expect_equal(nrow(knockout$removed_edges), 6)
  expect_false(any(c(knockout$sig_network$from, knockout$sig_network$to, knockout$gr_network$from, knockout$gr_network$to) == "T2"))

  expect_error(knockout_gene_networks("G3", networks$lr, networks$sig, networks$gr, sources = "unknown_source"), "unknown_source")
  expect_error(knockout_gene_networks("G3", networks$lr, networks$sig, networks$gr, edges = "outgoing"))
  expect_error(knockout_gene_networks(3, networks$lr, networks$sig, networks$gr))
})
test_that("compare_ligand_target_matrices: only changes in the order of gene set vs background genes change aupr_corrected", {
  # g1, g2: gene set; g3-g6: background; g7: in the matrix but not evaluated
  genes = paste0("g", 1:7)
  reference = matrix(c(0.9, 0.7, 0.8, 0.6, 0.5, 0.4, 0.95,   # A: g1 (gene set) first, then g3 (background), then g2 (gene set)
                       0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0),     # B: both gene set genes last
                     ncol = 2, dimnames = list(genes, c("A", "B")))
  alternative = reference
  alternative["g1", "A"] = 0.75                # g1 drops below background gene g3
  alternative["g7", "A"] = 0                   # g7 is not evaluated
  alternative[, "B"] = 10 * reference[, "B"]   # same gene order for B

  comparison = compare_ligand_target_matrices(reference, alternative, geneset = c("g1", "g2"),
                                              background_expressed_genes = c("g3", "g4", "g5", "g6"), potential_ligands = c("A", "B"))
  changes = comparison$ligand_changes

  # Step-wise AUPR = mean precision at the gene set genes; aupr_corrected subtracts the gene set share 2/6
  # A reference: gene set genes at ranks 1 and 3 -> (1/1 + 2/3) / 2 - 2/6 = 0.5
  # A alternative: gene set genes at ranks 2 and 3 -> (1/2 + 2/3) / 2 - 2/6 = 0.25
  # B: gene set genes at ranks 5 and 6 -> (1/5 + 2/6) / 2 - 2/6 = -1/15, unchanged by the rescaling
  expect_equal(changes$test_ligand, c("A", "B"))
  expect_equal(changes$aupr_corrected_reference, c(0.5, -1/15))
  expect_equal(changes$aupr_corrected_alternative, c(0.25, -1/15))
  expect_equal(changes$delta_aupr_corrected, c(-0.25, 0))
  expect_equal(changes$rank_reference, c(1, 2))
  expect_equal(changes$rank_alternative, c(1, 2))
  # A: only g1 changed among the evaluated genes (g7 is not evaluated); B: all 6 changed, in the same order
  expect_equal(changes$n_genes_changed, c(1, 6))
  # A: g1 and g3 swap ranks 1 and 2 -> Spearman 1 - 6 * 2 / (6 * 35); B: same order -> exactly 1
  expect_equal(changes$spearman, c(1 - 12 / 210, 1))

  # Default genes_oi: evaluated genes whose score changed for at least one ligand (all 6 through B)
  expect_setequal(unique(comparison$gene_changes$gene), paste0("g", 1:6))

  genes_oi_changes = compare_ligand_target_matrices(reference, alternative, c("g1", "g2"), c("g3", "g4", "g5", "g6"),
                                                    c("A", "B"), genes_oi = c("g1", "g7"))$gene_changes
  g1_A = genes_oi_changes %>% filter(gene == "g1", test_ligand == "A")
  expect_equal(c(g1_A$score_reference, g1_A$score_alternative, g1_A$rank_reference, g1_A$rank_alternative), c(0.9, 0.75, 1, 2))
  expect_true(g1_A$in_geneset)
  # g7 has scores but no rank: it is not evaluated, so its change cannot affect aupr_corrected
  g7_A = genes_oi_changes %>% filter(gene == "g7", test_ligand == "A")
  expect_equal(c(g7_A$score_reference, g7_A$score_alternative), c(0.95, 0))
  expect_true(is.na(g7_A$rank_reference) & is.na(g7_A$rank_alternative))

  expect_error(compare_ligand_target_matrices(reference, alternative, c("g1", "g2"), c("g3", "g4"), c("A", "C")), "columns")
})
test_that("compare_ligand_target_matrices: tied genes are ranked at the end of their tie block and missing genes are reported", {
  genes = paste0("g", 1:5)
  reference = matrix(c(0.5, 0.5, 0.5, 0.2, 0.1), ncol = 1, dimnames = list(genes, "A"))
  alternative = reference[1:4, , drop = FALSE]   # g5 is no row of the alternative matrix
  expect_warning(comparison <- compare_ligand_target_matrices(reference, alternative, c("g1", "g4"), c("g2", "g3", "g5"), "A"),
                 "Only in the reference: g5")
  # By default only g5 is reported (no score changed), without a rank in the alternative
  expect_equal(comparison$gene_changes$gene, "g5")
  expect_equal(c(comparison$gene_changes$rank_reference, comparison$gene_changes$rank_alternative), c(5, NA))
  # g1, g2 and g3 share the top score: all three get rank 3
  ties = suppressWarnings(compare_ligand_target_matrices(reference, alternative, c("g1", "g4"), c("g2", "g3", "g5"), "A",
                                                         genes_oi = c("g1", "g2", "g3")))$gene_changes
  expect_equal(ties$rank_reference, c(3, 3, 3))
  expect_equal(ties$rank_alternative, c(3, 3, 3))
})
test_that("assess_gene_knockout builds both models the same way and compares them", {
  networks = toy_networks()
  geneset = c("G3", "G6")
  background = c("G1", "G2", "G4", "G5")
  assessment = assess_gene_knockout("G3", networks$lr, networks$sig, networks$gr, toy_weights, geneset, background, c("L1", "L2"),
                                    lr_sig_hub = 0, gr_hub = 0.5, ltf_cutoff = 0, damping_factor = 0.5,
                                    sources = "gr_a", edges = "target")
  expect_equal(nrow(assessment$removed_edges), 2)

  # The reference model is the standard construction from the complete networks
  weighted_networks = construct_weighted_networks(networks$lr, networks$sig, networks$gr, toy_weights) %>% apply_hub_corrections(0, 0.5)
  expected_reference = construct_ligand_target_matrix(weighted_networks, networks$lr, list("L1", "L2"), ltf_cutoff = 0, damping_factor = 0.5)
  expect_equal(assessment$ligand_target_matrix_reference, expected_reference)

  # G3 keeps its gr_b interaction, so it stays in the model; only its own scores change, and they go down
  reference = assessment$ligand_target_matrix_reference
  knockout = assessment$ligand_target_matrix_knockout
  expect_equal(rownames(knockout), rownames(reference))
  expect_equal(rownames(reference)[rowSums(reference != knockout) > 0], "G3")
  expect_true(all(knockout["G3", ] < reference["G3", ]))
  expect_equal(assessment$gene_changes$gene, c("G3", "G3"))
  expect_equal(assessment$gene_changes$score_alternative, unname(knockout["G3", assessment$gene_changes$test_ligand]))

  # Reusing the reference model gives the same result
  reused = assess_gene_knockout("G3", networks$lr, networks$sig, networks$gr, toy_weights, geneset, background, c("L1", "L2"),
                                lr_sig_hub = 0, gr_hub = 0.5, ltf_cutoff = 0, damping_factor = 0.5,
                                sources = "gr_a", edges = "target", ligand_target_matrix_reference = reference)
  expect_equal(reused$ligand_changes, assessment$ligand_changes)

  # A potential ligand without any interaction left cannot be scored
  expect_error(assess_gene_knockout("L1", networks$lr, networks$sig, networks$gr, toy_weights, geneset, background, c("L1", "L2"),
                                    lr_sig_hub = 0, gr_hub = 0.5, ltf_cutoff = 0, damping_factor = 0.5, edges = "all"),
               "no interactions left")
})
test_that("The ligand activity diagnostics plots are made", {
  ligand_changes = tibble(test_ligand = c("A", "B", "C", "D"),
                          aupr_corrected_reference = c(0.30, 0.20, 0.10, 0.05),
                          aupr_corrected_alternative = c(0.10, 0.25, 0.10, 0.05),
                          delta_aupr_corrected = c(-0.20, 0.05, 0, 0),
                          rank_reference = c(1, 2, 3, 4),
                          rank_alternative = c(2, 1, 3, 4),
                          n_genes_changed = c(10, 5, 0, 2),
                          spearman = c(0.9, 0.99, 1, 0.999))

  activity_plot = make_ligand_activity_change_plot(ligand_changes, top_n = 2, n_labels = 1)
  expect_s3_class(activity_plot, "ggplot")
  # Only the ligand with the largest change is labelled, with its ranks in both models
  expect_equal(activity_plot$data$label[activity_plot$data$label != ""], "A (1 \u2192 2)")

  gene_order_plot = make_ligand_activity_change_plot(ligand_changes, x_axis = "gene_order")
  expect_s3_class(gene_order_plot, "ggplot")
  # Ligand C kept its gene order (1 - Spearman = 0) and cannot be shown on the log scale
  expect_false("C" %in% gene_order_plot$data$test_ligand)

  rank_plot = make_ligand_rank_change_plot(ligand_changes, top_n = 1)
  expect_s3_class(rank_plot, "ggplot")
  # A leaves the top 1 and B enters it
  expect_equal(as.character(rank_plot$data$status[rank_plot$data$test_ligand == "A"]), "Left the top 1 (1)")
  expect_equal(as.character(rank_plot$data$status[rank_plot$data$test_ligand == "B"]), "Entered the top 1 (1)")

  expect_error(make_ligand_activity_change_plot(ligand_changes, x_axis = "score"))
  expect_error(make_ligand_rank_change_plot(ligand_changes %>% select(-rank_alternative)))
  expect_equal(format_change(c(-0.10301, 0.00086, 0)), c("-0.10", "+0.00086", "0"))
  expect_equal(format_ligand_rank(c(3, 14.5)), c("3", "14.5"))
})
