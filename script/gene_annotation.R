# Extract gene symbols once from the same GTF used for counting.
read_gtf_symbols <- function(path) {
    con <- if (grepl("\\.gz$", path, ignore.case = TRUE)) gzfile(path, "rt") else file(path, "rt")
    on.exit(close(con), add = TRUE)
    extract_attr <- function(x, key) {
        pattern <- paste0('(?:^|;)[[:space:]]*', key, '[[:space:]]+"([^"]+)"')
        matches <- regmatches(x, regexec(pattern, x, perl = TRUE))
        vapply(matches, function(m) if (length(m) > 1L) m[[2L]] else NA_character_, character(1))
    }
    chunks <- list()
    repeat {
        lines <- readLines(con, n = 50000L, warn = FALSE)
        if (!length(lines)) break
        lines <- lines[grepl('^[^#\\t]+\\t[^\\t]+\\tgene\\t', lines, perl = TRUE)]
        if (!length(lines)) next
        fields <- strsplit(lines, "\t", fixed = TRUE)
        if (any(lengths(fields) != 9L)) stop("Malformed GTF gene record")
        attrs <- vapply(fields, function(x) x[[9L]], character(1))
        gene_ids <- sub("\\.[0-9]+$", "", extract_attr(attrs, "gene_id"))
        gene_names <- extract_attr(attrs, "gene_name")
        keep <- !is.na(gene_ids) & !is.na(gene_names) & nzchar(gene_names)
        chunks[[length(chunks) + 1L]] <- data.frame(id = gene_ids[keep], symbol = gene_names[keep])
    }
    if (!length(chunks)) stop("No gene records found in GTF: ", path)
    mapping <- unique(do.call(rbind, chunks))
    if (!nrow(mapping)) stop("No gene_id/gene_name pairs found in GTF: ", path)
    ambiguous <- unique(mapping$id[duplicated(mapping$id)])
    if (length(ambiguous)) {
        warning(length(ambiguous), " ambiguous Ensembl IDs in GTF; SYMBOL left empty")
        mapping <- mapping[!mapping$id %in% ambiguous, , drop = FALSE]
    }
    setNames(mapping$symbol, mapping$id)
}

mapping <- read_gtf_symbols(snakemake@input[[1]])
write.table(data.frame(id=names(mapping), symbol=unname(mapping)),
            snakemake@output[[1]], sep="\t", row.names=FALSE,
            quote=TRUE, qmethod="double", fileEncoding="UTF-8")
