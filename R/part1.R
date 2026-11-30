part1_expression_file <- "data/raw/GD462.GeneQuantRPKM.50FN.samplename.resk10.txt.gz"
part1_gtf_file <- "data/raw/ensembl_GRCh37_2013_09.genes.gtf.gz"
part1_annotation_file <- "data/processed/gene_annot_ensembl_grch37_2013_09.tsv.gz"
part1_ensdb_file <- "data/processed/ensembl_grch37_2013_09.sqlite"
part1_genotype_dir <- "data/processed/LDREF"
part1_cis_window_bp <- 500000

prepare_part1_annotation <- function() {
  if (file.exists(part1_annotation_file)) {
    return(invisible(NULL))
  }

  if (!file.exists(part1_gtf_file)) {
    stop("Download genes.gtf.gz from the Ensembl 2013_09 geneset directory to ",
         part1_gtf_file, ". See README.md.")
  }
  con <- gzfile(part1_gtf_file, "rt")
  on.exit(close(con), add = TRUE)
  header <- readLines(con, n = 5L)
  if (!"#!genome-build GRCh37.p13" %in% header ||
      !"#!genebuild-last-updated 2013-09" %in% header) {
    stop("The annotation must be the Ensembl GRCh37.p13 2013-09 GTF.")
  }

  gene_lines <- character()
  repeat {
    lines <- readLines(con, n = 50000L)
    if (!length(lines)) break
    gene_lines <- c(gene_lines, lines[grepl("^[^\t]+\t[^\t]+\tgene\t", lines)])
  }
  if (!length(gene_lines)) stop("No gene records found in ", part1_gtf_file)
  genes <- read.delim(text = gene_lines, header = FALSE, quote = "",
                      comment.char = "", colClasses = "character")
  genes <- genes[genes$V1 %in% as.character(1:22), , drop = FALSE]
  attribute <- function(key) {
    pattern <- paste0('(?:^|;)[[:space:]]*', key, ' "([^";]*)"')
    matches <- regmatches(genes$V9, regexec(pattern, genes$V9, perl = TRUE))
    vapply(matches, function(value) if (length(value) == 2L) value[2L] else NA_character_,
           character(1))
  }
  gene_id <- attribute("gene_id")
  gene_name <- attribute("gene_name")
  annotation <- data.frame(
    ID = ifelse(is.na(gene_name) | gene_name == "", gene_id, gene_name),
    CHR = genes$V1,
    START = as.integer(genes$V4),
    STOP = as.integer(genes$V5),
    SYM = gene_id,
    TYPE = attribute("gene_biotype")
  )
  if (anyNA(annotation) || anyDuplicated(annotation$SYM) ||
      any(annotation$START < 1L | annotation$STOP < annotation$START)) {
    stop("Invalid or duplicate gene records in ", part1_gtf_file)
  }
  annotation <- annotation[order(as.integer(annotation$CHR), annotation$START,
                                 annotation$SYM), ]
  annotation_dir <- dirname(part1_annotation_file)
  dir.create(annotation_dir, recursive = TRUE, showWarnings = FALSE)
  temporary_file <- tempfile(tmpdir = annotation_dir)
  on.exit(unlink(temporary_file), add = TRUE)
  output <- gzfile(temporary_file, "wt")
  tryCatch(write_part1_table(annotation, output), finally = close(output))
  if (!file.rename(temporary_file, part1_annotation_file)) {
    stop("Could not save the annotation to ", part1_annotation_file)
  }
}

# Build the regional plot database from the same downloaded annotation.
prepare_part1_ensdb <- function() {
  prepare_part1_annotation()
  if (!file.exists(part1_ensdb_file)) {
    temporary_file <- tempfile(tmpdir = dirname(part1_ensdb_file), fileext = ".sqlite")
    on.exit(unlink(temporary_file))
    ensembldb::ensDbFromGtf(
      gtf = part1_gtf_file, outfile = temporary_file,
      organism = "Homo_sapiens", genomeVersion = "GRCh37", version = 75
    )
    if (!file.rename(temporary_file, part1_ensdb_file)) {
      stop("Could not save the plotting database to ", part1_ensdb_file)
    }
  }
  ensembldb::EnsDb(part1_ensdb_file)
}

# Save tab-separated results without quotes or row numbers.
write_part1_table <- function(x, file) {
  write.table(x, file, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}

# Load expression and annotation data, match genes, and define cis windows.
read_part1_inputs <- function(chromosomes = 1:22) {
  prepare_part1_annotation()

  # Read the expression table, preserving sample IDs.
  expression <- read.delim(
    gzfile(part1_expression_file),
    check.names = FALSE
  )

  # Sample IDs skip the first 4 columns, which are metadata
  sample_ids <- names(expression)[5:466]

  keep_rows <- !is.na(match(expression$Chr, chromosomes))
  expression <- expression[keep_rows, , drop = FALSE]

  # Strip version suffix from Ensembl gene IDs to match annotation file.
  expression$ensembl_id <- sub("[.][0-9]+$", "", expression$TargetID)

  annotation <- read.delim(gzfile(part1_annotation_file), colClasses = "character")
  required <- c("ID", "CHR", "START", "STOP", "SYM", "TYPE")

  # Keep protein-coding genes on selected chromosomes and the required annotation columns.
  keep_genes <- annotation$TYPE == "protein_coding" & !is.na(match(annotation$CHR, chromosomes))
  genes <- annotation[keep_genes, required, drop = FALSE]

  genes$expression_row <- match(genes$SYM, expression$ensembl_id)
  genes$has_expression <- !is.na(genes$expression_row)

  genes$gene_start <- as.numeric(genes$START)
  genes$gene_end <- as.numeric(genes$STOP)

  # genes$window_start defines the -500kb cis-SNP for each gene. 
  genes$window_start <- pmax(1, genes$gene_start - part1_cis_window_bp)

  # genes$window_end defines the +500kb cis-SNP for each gene.
  genes$window_end <- genes$gene_end + part1_cis_window_bp

  list(expression = expression, genes = genes, sample_ids = sample_ids)
}

fit_cis_regressions <- function(genotypes, expression, variants) {
  stopifnot(nrow(genotypes) == length(expression), ncol(genotypes) == nrow(variants)) # Not necessary
  
  X <- genotypes
  y <- expression
  observed <- rep(nrow(X), ncol(X))
  mean_by_snp <- colMeans(X, na.rm = TRUE)

  # Keep SNPs where the number of copies of the effect allele differs across individuals.
  has_variance <- apply(X, 2, var) > 0
  if (!any(has_variance)) return(NULL)
  # Build feature vector
  X <- X[, has_variance, drop = FALSE]
  variants <- variants[has_variance, , drop = FALSE]
  observed <- observed[has_variance]
  mean_by_snp <- mean_by_snp[has_variance]

  # Fit to linear regression model for each SNP
  # Extracts the coefficients, standard errors, and p-values.
  fits <- lapply(seq_len(ncol(X)), function(j) {
    fit <- lm(y ~ X[, j])
    coefficients <- summary(fit)$coefficients
    c(
      intercept = coefficients["(Intercept)", "Estimate"],
      beta = coefficients["X[, j]", "Estimate"],
      standard_error = coefficients["X[, j]", "Std. Error"],
      p_value = coefficients["X[, j]", "Pr(>|t|)"]
    )
  })

  # Builds matrix of estimates for each SNP
  estimates <- matrix(
    NA_real_,
    nrow = length(fits),
    ncol = 4,
    dimnames = list(NULL, c("intercept", "beta", "standard_error", "p_value"))
  )

  for (j in seq_along(fits)) {
    estimates[j, ] <- fits[[j]]
  }

  result <- data.frame(snp = variants$SNP, snp_bp = variants$BP,
                       effect_allele = variants$A1, other_allele = variants$A2,
                       beta = estimates[, "beta"],
                       standard_error = estimates[, "standard_error"],
                       p_value = estimates[, "p_value"],
                       intercept = estimates[, "intercept"],
                       n_samples = length(y), n_genotyped = observed,
                       mean_effect_allele_dosage = mean_by_snp, stringsAsFactors = FALSE)
  if (!nrow(result)) {
    return(NULL)
  }
  result
}

map_part1_chromosome <- function(inputs, chromosome, output_dir) {
  # Build the chromosome file prefix and read variant and sample metadata.
  prefix <- file.path(part1_genotype_dir, paste0("1000G.EUR.", chromosome))
  bim <- read.table(paste0(prefix, ".bim"), colClasses = "character",
                    col.names = c("CHR", "SNP", "CM", "BP", "A1", "A2"))
  fam <- read.table(paste0(prefix, ".fam"), colClasses = "character",
                    col.names = c("FID", "IID", "father", "mother", "sex", "phenotype"))
                    
  # Convert SNP positions to numbers for cis-window comparisons.
  bim$BP <- as.numeric(bim$BP)

  # Match genotype and expression samples in genotype file order.
  has_expression_sample <- !is.na(match(fam$IID, inputs$sample_ids))
  shared <- fam$IID[has_expression_sample]

  # Open the genotype matrix and find the rows for the matched samples.
  genos <- BEDMatrix::BEDMatrix(paste0(prefix, ".bed"), simple_names = TRUE)
  genotype_rows <- match(shared, fam$IID)
  # Select genes on this chromosome with expression data.
  genes <- inputs$genes[inputs$genes$CHR == chromosome & inputs$genes$has_expression, , drop = FALSE]

  # Save the family and individual IDs for matched samples.
  write_part1_table(fam[genotype_rows, c("FID", "IID")],
                    file.path(output_dir, paste0("chr", chromosome, "_matched_samples.tsv")))

  # Open the compressed results file and initialize the run summary.
  output_file <- file.path(output_dir, paste0("chr", chromosome, "_cis_eqtl.tsv.gz"))
  con <- gzfile(output_file, "wt")
  on.exit(close(con), add = TRUE)
  first <- TRUE
  top_hits <- list()
  summaries <- vector("list", nrow(genes))
  total_pairs <- 0L
  for (i in seq_len(nrow(genes))) {
    # Find SNPs in the gene's cis window and align expression to genotype rows.
    gene <- genes[i, , drop = FALSE]
    cols <- which(bim$BP >= gene$window_start & bim$BP <= gene$window_end)
    y <- as.numeric(unlist(inputs$expression[gene$expression_row, shared, drop = FALSE],
                            use.names = FALSE))

    # Testing needs 3+ usable expression values that vary.
    # If nearby SNPs exist but none vary in allele count, mark "no_testable_variants".
    stats <- NULL
    status <- if (!length(cols)) "no_cis_variants" else "no_testable_variants"
    if (sum(is.finite(y)) < 3L) {
      status <- "insufficient_expression"
    } else if (var(y[is.finite(y)]) == 0) {
      status <- "constant_expression"
    } else if (length(cols)) {
      X <- as.matrix(genos[genotype_rows, cols, drop = FALSE])
      stats <- fit_cis_regressions(X, y, bim[cols, , drop = FALSE])
      if (!is.null(stats)) status <- "tested"
    }

    # Record how many SNPs were found and tested and why testing was skipped, if applicable.
    if (is.null(stats)) {
      n_tested <- 0
    } else {
      n_tested <- nrow(stats)
    }
    summaries[[i]] <- data.frame(chromosome = chromosome, gene_id = gene$SYM,
                                 gene_symbol = gene$ID, n_cis_variants = length(cols),
                                 n_tested = n_tested, n_expression = sum(is.finite(y)), status = status)

    # Write the association results and save the lowest-p-value SNP for this gene.
    if (n_tested) {
      stats <- cbind(data.frame(chromosome = chromosome, gene_id = gene$SYM,
                                gene_symbol = gene$ID, gene_start = gene$gene_start,
                                gene_end = gene$gene_end, window_start = gene$window_start,
                                window_end = gene$window_end), stats)
      write.table(stats, con, sep = "\t", quote = FALSE, row.names = FALSE,
                  col.names = first, na = "NA")
      first <- FALSE
      total_pairs <- total_pairs + n_tested
      top_hits[[length(top_hits) + 1L]] <- stats[which.min(stats$p_value), , drop = FALSE]
    }
  }

  # Save the per-gene summary and return the top hits and chromosome totals.
  summaries <- do.call(rbind, summaries)
  write_part1_table(summaries, file.path(output_dir, paste0("chr", chromosome, "_gene_summary.tsv")))

  top_hits_table <- if (length(top_hits) > 0) {
    do.call(rbind, top_hits)
  } else {
    NULL
  }

  list(
    top_hits = top_hits_table,
    summary = data.frame(
      chromosome = chromosome,
      n_genotype_samples = nrow(fam),
      n_matched_samples = length(shared),
      n_variants = nrow(bim),
      n_genes_attempted = nrow(genes),
      n_genes_tested = sum(summaries$status == "tested"),
      n_pairs_tested = total_pairs
    )
  )
}

run_part1 <- function(output_dir, chromosomes = 1:22) {
  if (dir.exists(output_dir)) {
    stop("Output directory already exists: ", output_dir,
         ". Choose a new output_dir for a fresh run.")
  }
  
  # Load expression and gene annotations, then create the output directory.
  inputs <- read_part1_inputs(chromosomes)
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  # Creates a list for each chromosome
  # Result is poplated from our map function
  results <- vector("list", length(chromosomes))
  for (i in seq_along(chromosomes)) {
    results[[i]] <- map_part1_chromosome(inputs, chromosomes[i], output_dir)
  }
  
  # Combine the per-chromosome summaries into one table.
  summary <- NULL
  for (chromosome_result in results) {
    summary <- rbind(summary, chromosome_result$summary)
  }

  total_pairs <- sum(summary$n_pairs_tested)
  if (!total_pairs) {
    stop("No associations were tested; inspect per-chromosome gene summaries.")
  }

  top_hits <- NULL
  for (chromosome_result in results) {
    top_hits <- rbind(top_hits, chromosome_result$top_hits)
  }

  write_part1_table(summary, file.path(output_dir, "chromosome_summary.tsv"))
  write_part1_table(top_hits, file.path(output_dir, "top_hit_per_gene.tsv"))
  writeLines("All configured chromosomes completed.", file.path(output_dir, "COMPLETE.txt"))

  print(head(summary))
  invisible(summary)
}
         
