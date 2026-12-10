# Ligand-receptor table: columns ligand, receptor; optional ligand_subunits / receptor_subunits ("A_B").
# Returns the unique pairs with subunit gene lists, and how many have all their genes in `genes`.
.lr_table <- function(lr, genes) {
  lr <- as.data.frame(lr, stringsAsFactors = FALSE)
  if (!all(c("ligand", "receptor") %in% names(lr))) stop("lr needs columns ligand and receptor")
  sub <- function(col, main) {
    v <- if (col %in% names(lr)) as.character(lr[[col]]) else as.character(lr[[main]])
    bad <- is.na(v) | v == ""
    v[bad] <- as.character(lr[[main]])[bad]
    strsplit(v, "_", fixed = TRUE)
  }
  out <- data.frame(ligand = as.character(lr$ligand), receptor = as.character(lr$receptor), stringsAsFactors = FALSE)
  out$lg <- sub("ligand_subunits", "ligand"); out$rg <- sub("receptor_subunits", "receptor")
  out <- out[!duplicated(paste(out$ligand, out$receptor)), , drop = FALSE]
  all_g <- unique(unlist(c(out$lg, out$rg)))
  if (is.null(genes)) return(list(genes = all_g))
  ok <- vapply(seq_len(nrow(out)), function(i) all(c(out$lg[[i]], out$rg[[i]]) %in% genes), TRUE)
  list(table = out[ok, , drop = FALSE], n = nrow(out), n_covered = sum(ok), genes = all_g)
}
