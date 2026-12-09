# mod_term_extract.R -- genes ("nodes") of chosen GO / Reactome ORA terms, cnetplots restricted
# to those terms and heatmaps of their genes. Driven by the `term_extract` argument of
# expressom() (or by an `expressom_config.R` file, see `.load_expressom_config()`).

# ---- project config file ----------------------------------------------------------------------

#' Read an optional project config file
#'
#' `expressom_config.R` (next to the sample table, or the file given in `config_file`) must
#' return a named list whose names are arguments of `expressom()`, e.g.
#' `list(condition_labels = c(KOOE = "RANK OE"), zscore_genes = c("Ccl20", "Vcam1"))`.
#' Values only fill arguments that were NOT passed explicitly in the call.
#' @keywords internal
.load_expressom_config <- function(p, explicit) {
  cfg_file <- p$config_file
  if (is.null(cfg_file)) {
    cand <- file.path(dirname(p$sample_table), "expressom_config.R")
    if (!file.exists(cand)) return(p)
    cfg_file <- cand
  }
  if (identical(cfg_file, FALSE)) return(p)
  if (!file.exists(cfg_file)) stop("config_file not found: ", cfg_file, call. = FALSE)
  cfg <- source(cfg_file, local = new.env(parent = globalenv()))$value
  if (!is.list(cfg) || is.null(names(cfg))) {
    stop("config file '", cfg_file, "' must return a named list of expressom() arguments.", call. = FALSE)
  }
  bad <- setdiff(names(cfg), names(p))
  if (length(bad)) warning("config file: unknown argument(s) ignored: ", paste(bad, collapse = ", "), call. = FALSE)
  used <- character()
  for (nm in intersect(names(cfg), names(p))) {
    if (!(nm %in% explicit)) {
      p[nm] <- list(cfg[[nm]])
      used <- c(used, nm)
    }
  }
  if (length(used)) message("Config file ", cfg_file, " applied: ", paste(used, collapse = ", "))
  p
}

# ---- helpers ------------------------------------------------------------------------------------

.te_norm <- function(x) tolower(trimws(gsub("\\s+", " ", gsub("[\r\n]+", " ", x))))

.te_select_terms <- function(ora_df, patterns, label = "") {
  desc <- .te_norm(ora_df$Description)
  keep <- rep(FALSE, nrow(ora_df))
  for (pt in patterns) {
    hit <- grepl(pt, desc, perl = TRUE)
    if (!any(hit)) message("   [", label, "] no term matches /", pt, "/")
    keep <- keep | hit
  }
  out <- ora_df[keep, , drop = FALSE]
  if (nrow(out)) {
    message("   [", label, "] ", nrow(out), " term(s): ",
            paste(gsub("\\s+", " ", out$Description), collapse = " | "))
  }
  out
}

.te_long <- function(terms_df, res_tbl, source, circled = character()) {
  rows <- lapply(seq_len(nrow(terms_df)), function(i) {
    g <- unique(strsplit(as.character(terms_df$geneID[i]), "/", fixed = TRUE)[[1]])
    data.frame(source = source, term_id = terms_df$ID[i],
               term = gsub("\\s+", " ", terms_df$Description[i]),
               term_p_adjust = if ("p.adjust" %in% colnames(terms_df)) terms_df$p.adjust[i] else NA_real_,
               ora_origin = if ("ora_origin" %in% colnames(terms_df)) terms_df$ora_origin[i] else "ORA table",
               gene = g, stringsAsFactors = FALSE)
  })
  long <- do.call(rbind, rows)
  m <- match(long$gene, res_tbl$gene)
  long$log2FoldChange <- res_tbl$log2FoldChange[m]
  long$padj <- res_tbl$padj[m]
  long$direction <- ifelse(is.na(long$log2FoldChange), NA_character_,
                           ifelse(long$log2FoldChange > 0, "up", "down"))
  long$circled_in_figure <- long$gene %in% circled
  long[order(long$term, -abs(long$log2FoldChange)), ]
}

.te_wide <- function(long) {
  genes <- unique(long$gene)
  w <- data.frame(gene = genes, stringsAsFactors = FALSE)
  m <- match(genes, long$gene)
  w$log2FoldChange <- long$log2FoldChange[m]
  w$padj <- long$padj[m]
  tm <- unique(long$term)
  for (t in tm) w[[t]] <- genes %in% long$gene[long$term == t]
  w$n_terms <- rowSums(w[, tm, drop = FALSE])
  w[order(-w$n_terms, -abs(w$log2FoldChange)), ]
}

# DESeq object with gene symbols as row names (same mapping as .stage_dge_plots())
.te_symbol_dds <- function(res_list, tx_data) {
  dds <- res_list$dds
  clean <- strip_ensembl_version(rownames(dds))
  sym <- tx_data$gene_map$symbol[match(clean, tx_data$gene_map$ensembl)]
  bad <- is.na(sym) | sym == ""
  sym[bad] <- clean[bad]
  rownames(dds) <- make.unique(sym)
  dds
}

.te_cnet <- function(terms_df, fold_changes, file_pdf, file_png = NULL, width = 12, height = 12) {
  df <- terms_df
  df$Description <- gsub("\\s+", " ", df$Description)
  rownames(df) <- df$ID
  gs <- lapply(strsplit(as.character(df$geneID), "/", fixed = TRUE), unique)
  names(gs) <- df$ID
  x <- methods::new("enrichResult",
    result = df, pvalueCutoff = 1, pAdjustMethod = "BH", qvalueCutoff = 1,
    gene = unique(unlist(gs)), universe = character(), geneSets = gs,
    organism = "Mus musculus", keytype = "SYMBOL", ontology = "UNKNOWN",
    readable = TRUE)
  p <- enrichplot::cnetplot(x, showCategory = nrow(df), foldChange = fold_changes) +
    ggplot2::scale_color_gradient2(
      low = .de_direction_colors()[["down"]], mid = "white",
      high = .de_direction_colors()[["up"]], midpoint = 0, name = "log2 fold change")
  ggplot2::ggsave(file_pdf, p, width = width, height = height, device = .pdf_device(), limitsize = FALSE)
  if (!is.null(file_png)) {
    ggplot2::ggsave(file_png, p, width = width, height = height, dpi = 200, bg = "white", limitsize = FALSE)
  }
  message("   -> cnetplot saved: ", file_pdf)
  invisible(p)
}

# ---- relaxed ORA for terms that are not in the (cutoff-filtered) ORA table ----------------------

.te_organism <- function(ensdb_name) {
  if (grepl("Mmusculus", ensdb_name %||% "")) return(list(reactome = "mouse", orgdb = "org.Mm.eg.db"))
  if (grepl("Hsapiens", ensdb_name %||% "")) return(list(reactome = "human", orgdb = "org.Hs.eg.db"))
  if (grepl("Rnorvegicus", ensdb_name %||% "")) return(list(reactome = "rat", orgdb = "org.Rn.eg.db"))
  NULL
}
`%||%` <- function(a, b) if (is.null(a)) b else a

# Re-runs the ORA of `src` with NO p-value / q-value cutoff (same DEG definition as the pipeline:
# padj < ora_padj_cutoff, same universe) so that terms that just missed the cutoffs can still be shown.
.te_relaxed_ora <- function(src, p, res_tbl, logger = message) {
  org <- .te_organism(p$ensembl_package_name)
  if (is.null(org)) { logger("   [", src, "] relaxed ORA: unsupported organism"); return(NULL) }
  if (!"entrezid" %in% colnames(res_tbl)) { logger("   [", src, "] relaxed ORA: no entrezid column"); return(NULL) }
  ok <- !is.na(res_tbl$entrezid) & res_tbl$entrezid != ""
  universe <- unique(as.character(res_tbl$entrezid[ok]))
  cut <- p$ora_padj_cutoff %||% 0.05
  deg <- unique(as.character(res_tbl$entrezid[ok & !is.na(res_tbl$padj) & res_tbl$padj < cut]))
  logger("   [", src, "] relaxed ORA on ", length(deg), " DEGs (padj < ", cut, "), no p/q cutoff")
  x <- if (identical(src, "Reactome")) {
    ReactomePA::enrichPathway(gene = deg, universe = universe, organism = org$reactome,
                              pvalueCutoff = 1, qvalueCutoff = 1, minGSSize = 5, readable = TRUE)
  } else {
    clusterProfiler::enrichGO(gene = deg, universe = universe,
                              OrgDb = getExportedValue(org$orgdb, org$orgdb), keyType = "ENTREZID",
                              ont = sub("^GO_", "", src), pvalueCutoff = 1, qvalueCutoff = 1,
                              minGSSize = 5, readable = TRUE)
  }
  df <- as.data.frame(x)
  if (!nrow(df)) return(NULL)
  df$ora_origin <- "relaxed ORA (no cutoff)"
  df
}

# Terms matching `patterns`; patterns with no hit in the ORA table are searched in a relaxed ORA
.te_collect_terms <- function(ora, patterns, src, p, res_tbl, logger = message) {
  has_hit <- vapply(patterns, function(pt) any(grepl(pt, .te_norm(ora$Description), perl = TRUE)), logical(1))
  out <- .te_select_terms(ora, patterns[has_hit], src)
  if (nrow(out)) out$ora_origin <- "ORA table"
  if (any(!has_hit)) {
    logger("   [", src, "] not in the ORA table (cutoffs): ", paste(patterns[!has_hit], collapse = " | "))
    rel <- tryCatch(.te_relaxed_ora(src, p, res_tbl, logger), error = function(e) {
      logger("   [", src, "] relaxed ORA failed: ", conditionMessage(e)); NULL })
    if (!is.null(rel)) {
      add <- .te_select_terms(rel, patterns[!has_hit], paste0(src, " relaxed"))
      if (nrow(add)) {
        if (nrow(out)) {
          cols <- intersect(colnames(add), colnames(out))
          out <- rbind(out[, cols, drop = FALSE], add[, cols, drop = FALSE])
        } else {
          out <- add
        }
      }
    }
  }
  out
}

# ---- stage ----------------------------------------------------------------------------------------

#' Extract the genes of chosen ORA terms and redraw cnetplots / heatmaps for them
#'
#' `term_extract` is a named list; names are `GO_MF`, `GO_BP`, `GO_CC` or `Reactome`, values are
#' character vectors of regular expressions matched (case-insensitively, whitespace-normalised)
#' against the ORA term descriptions. Terms missing from the cutoff-filtered ORA table are searched
#' in a relaxed ORA (no p/q cutoff) and flagged in the `ora_origin` column. The optional element
#' `circled` (character vector of genes) adds a `circled_in_figure` column.
#' Outputs and a `term_extract_log.txt` go to `<out_dir>/ORA/Extracted_terms/`.
#' @keywords internal
.stage_term_extract <- function(ctx, tx_data, dge, padj_for_cnet = 0.05, max_heatmap_genes = 60) {
  p <- ctx$p
  te <- p$term_extract
  if (is.null(te) || length(te) == 0L || is.null(dge)) return(invisible(NULL))
  # file names of the pipeline use <level>_vs_<base> (ctx$comp_name has no underscores)
  comp <- paste0(p$level, "_vs_", p$base)
  circled <- as.character(te$circled)
  te$circled <- NULL

  dest <- safe_dir(file.path(p$out_dir, "ORA", "Extracted_terms"))
  log_file <- file.path(dest, "term_extract_log.txt")
  cat("ORA term extraction -- ", comp, " -- ", format(Sys.time()), "\n", file = log_file, sep = "")
  logger <- function(...) {
    line <- paste0(...)
    message(line)
    cat(line, "\n", file = log_file, append = TRUE, sep = "")
  }
  step <- function(label, expr) {
    tryCatch(expr, error = function(e) {
      logger("ERROR in '", label, "': ", conditionMessage(e), " [", paste(deparse(conditionCall(e)), collapse = " "), "]")
      NULL
    })
  }

  logger("Extracting genes of selected ORA terms...")
  res_tbl <- step("DE table", as.data.frame(dge$results_data$res_tbl))
  dds <- step("symbol DESeq object", .te_symbol_dds(dge$res_list, tx_data))
  if (is.null(res_tbl)) return(invisible(dest))
  d <- res_tbl[!is.na(res_tbl$padj) & res_tbl$padj < padj_for_cnet & !is.na(res_tbl$log2FoldChange), ]
  fc <- stats::setNames(d$log2FoldChange, d$gene)
  fc <- pmin(pmax(fc[!duplicated(names(fc))], -2), 2)

  all_long <- list()
  for (src in names(te)) {
    step(src, {
      csv <- if (identical(src, "Reactome")) {
        file.path(p$out_dir, "ORA", "Reactome", paste0("Reactome_ORA_", comp, ".csv"))
      } else {
        file.path(p$out_dir, "ORA", "GO", paste0(src, "_", comp, ".csv"))
      }
      ora <- if (file.exists(csv)) utils::read.csv(csv, stringsAsFactors = FALSE, check.names = FALSE) else {
        logger("   [", src, "] ORA table not found (", csv, "): relaxed ORA only")
        data.frame(ID = character(), Description = character(), geneID = character(), stringsAsFactors = FALSE)
      }
      terms <- .te_collect_terms(ora, te[[src]], src, p, res_tbl, logger)
      if (!nrow(terms)) { logger("   [", src, "] no requested term found"); next }

      long <- .te_long(terms, res_tbl, src, circled)
      all_long[[src]] <- long
      utils::write.csv(long, file.path(dest, paste0(src, "_selected_terms_genes_long_", comp, ".csv")), row.names = FALSE)
      utils::write.csv(.te_wide(long), file.path(dest, paste0(src, "_selected_terms_genes_wide_", comp, ".csv")), row.names = FALSE)
      writeLines(sort(unique(long$gene)), file.path(dest, paste0(src, "_selected_terms_gene_list_", comp, ".txt")))

      cp <- step(paste("cnetplot", src), .te_cnet(terms, fc,
             file.path(dest, paste0(src, "_selected_terms_Cnetplot_", comp, ".pdf")),
             file.path(dest, paste0(src, "_selected_terms_Cnetplot_", comp, ".png"))))
      if (!is.null(cp)) logger("   [", src, "] cnetplot written")

      g <- unique(long$gene[order(-abs(long$log2FoldChange))])
      if (!is.null(dds)) g <- g[g %in% rownames(dds)]
      if (length(g) > max_heatmap_genes) {
        logger("   [", src, "] ", length(g), " genes: heatmaps limited to the ", max_heatmap_genes, " largest |log2FC|")
        g <- g[seq_len(max_heatmap_genes)]
      }
      if (length(g) && !is.null(dds)) {
        hm_dir <- safe_dir(file.path(dest, paste0("Heatmaps_", src)))
        step(paste("z-score heatmap", src), plot_sample_zscore(dds, g, ctx$main_condition, p$level, p$base, hm_dir))
        step(paste("Xiang-style heatmap", src), plot_sample_zscore_xiang(dds, g, ctx$main_condition, p$level, p$base, hm_dir))
        step(paste("L2FC heatmap", src), plot_l2fc_heatmap(dds, g, ctx$main_condition, p$level, p$base, hm_dir))
      }
    })
  }
  if (length(all_long)) {
    utils::write.csv(do.call(rbind, all_long), file.path(dest, paste0("ALL_selected_terms_genes_", comp, ".csv")), row.names = FALSE)
  }
  logger("Done -> ", dest)
  invisible(dest)
}

#' Re-run the term extraction on an existing ExpressOM result folder
#'
#' No need to re-run the pipeline: reads `<out_dir>/Save_rdata/Results_<level>_vs_<base>.RData`,
#' the ORA tables and (if `term_extract` is NULL) the settings stored in `<out_dir>/log/expressom_run.json`.
#'
#' @param out_dir Result folder, e.g. `"./results_KOOE_vs_WT"`.
#' @param level,base Comparison.
#' @param term_extract Named list as in `expressom(term_extract = )`; NULL = take it from the run log.
#' @param condition_labels Optional display names, e.g. `c(KOOE = "RANK OE")`; NULL = from the run log.
#' @export
expressom_extract_terms <- function(out_dir, level, base = "WT", term_extract = NULL, condition_labels = NULL) {
  comp <- paste0(level, "_vs_", base)
  rdata <- file.path(out_dir, "Save_rdata", paste0("Results_", comp, ".RData"))
  if (!file.exists(rdata)) stop("Not found: ", rdata, call. = FALSE)
  e <- new.env(); load(rdata, envir = e)
  log_json <- file.path(out_dir, "log", "expressom_run.json")
  p <- if (file.exists(log_json) && requireNamespace("jsonlite", quietly = TRUE)) {
    jsonlite::read_json(log_json, simplifyVector = TRUE)
  } else list()
  p$out_dir <- out_dir; p$level <- level; p$base <- base
  if (!is.null(term_extract)) p$term_extract <- term_extract
  if (is.null(p$term_extract)) stop("No term_extract given and none found in ", log_json, call. = FALSE)
  if (is.list(p$term_extract) && !is.null(p$term_extract$circled)) p$term_extract$circled <- as.character(p$term_extract$circled)
  lab <- condition_labels %||% p$condition_labels
  old <- getOption("expressom.condition_labels")
  options(expressom.condition_labels = .validate_condition_labels(lab))
  on.exit(options(expressom.condition_labels = old), add = TRUE)
  ctx <- list(p = p, comp_name = comp, main_condition = "condition")
  dge <- list(results_data = e$results_data, res_list = e$res_list)
  .stage_term_extract(ctx, e$tx_data, dge)
}
