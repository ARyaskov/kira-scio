# Compare a serialized 10x MEX dataset with Seurat and scuttle.
# Usage: Rscript scripts/validate_seurat.R READER MEX_DIRECTORY [--seurat-only]

args <- commandArgs(trailingOnly = TRUE)
if (!(length(args) %in% c(2L, 3L)) ||
    (length(args) == 3L && args[3L] != "--seurat-only")) {
    stop("usage: validate_seurat.R READER MEX_DIRECTORY [--seurat-only]")
}
seurat_only <- length(args) == 3L
for (package in c("Seurat", "Matrix", if (!seurat_only) c("SingleCellExperiment", "scuttle"))) {
    if (!requireNamespace(package, quietly = TRUE)) {
        message("NOT_RUN R oracle: missing ", package)
        quit(status = 1)
    }
    message("REFERENCE ", package, " ", packageVersion(package))
}
if (seurat_only) {
    message("NOT_RUN scuttle: --seurat-only selected")
}

hex_label <- function(labels) {
    vapply(enc2utf8(labels), function(label) {
        paste(sprintf("%02x", as.integer(charToRaw(label))), collapse = "")
    }, character(1L), USE.NAMES = FALSE)
}

read_features <- function(directory) {
    candidates <- file.path(directory, c("features.tsv", "features.tsv.gz", "genes.tsv", "genes.tsv.gz"))
    existing <- candidates[file.exists(candidates)]
    if (length(existing) == 0L) {
        stop("no MEX feature labels found")
    }
    read.delim(existing[1L], header = FALSE, sep = "\t", quote = "",
               comment.char = "", colClasses = "character")
}

require_equal <- function(actual, expected, what) {
    if (!identical(actual, expected)) {
        stop("mismatch in ", what, call. = FALSE)
    }
}

require_close <- function(actual, expected, what, tolerance = 1e-12) {
    if (!isTRUE(all.equal(actual, unname(expected), tolerance = tolerance))) {
        stop("mismatch in ", what, call. = FALSE)
    }
}

compare <- function(binary, directory) {
    # Read10X 6.0.1 attaches feature IDs in the unique.features branch.
    # The equality checks below still reject any ID changed by make.unique.
    result <- Seurat::Read10X(directory, gene.column = 1L, unique.features = TRUE)
    features <- read_features(directory)
    if (is.list(result)) {
        # Read10X splits multimodal data into a list. Compare each modality
        # independently in its original order, including the GEX-only reader.
        if (!("Gene Expression" %in% names(result))) {
            stop("the test directory requires Gene Expression features")
        }
        expected_modes <- list(
            all = Matrix::sparseMatrix(
                i = integer(), j = integer(),
                dims = c(nrow(features), ncol(result[[1L]])),
                dimnames = list(features[[1L]], colnames(result[[1L]]))
            ) * 1,
            rna = result[["Gene Expression"]]
        )
        for (kind in names(result)) {
            keep <- which(features[[3L]] == kind)
            require_equal(as.character(rownames(result[[kind]])), features[[1L]][keep],
                          paste(kind, "feature IDs"))
            require_equal(colnames(result[[kind]]), colnames(expected_modes$all),
                          paste(kind, "barcodes"))
            expected_modes$all[keep, ] <- result[[kind]]
        }
    } else {
        expected_modes <- list(all = result, rna = result)
    }
    for (mode in names(expected_modes)) {
        matrix <- Matrix::drop0(expected_modes[[mode]])
        indices <- if (mode == "rna" && ncol(features) >= 3L) {
            which(features[[3L]] == "Gene Expression")
        } else {
            seq_len(nrow(features))
        }
        require_equal(as.character(rownames(matrix)), features[[1L]][indices], "feature IDs")
        symbols <- features[[2L]][indices]
        mask <- startsWith(symbols, "MT-")
        destination <- tempfile("scio-seurat-", fileext = ".tsv")
        on.exit(unlink(destination), add = TRUE)
        status <- system2(
            binary, shQuote(c(directory, "u64", "X", mode)), stdout = destination
        )
        if (status != 0L) {
            stop("kira-scio reader exited with status ", status)
        }
        rows <- read.delim(
            destination, header = FALSE, sep = "\t", quote = "", comment.char = "",
            col.names = paste0("V", seq_len(7L)), colClasses = "character", fill = TRUE
        )
        header <- rows[rows$V1 == "matrix", ]
        genes <- rows[rows$V1 == "gene", ]
        cells <- rows[rows$V1 == "cell", ]
        entries <- rows[rows$V1 == "entry", ]
        coordinates <- Matrix::summary(matrix)
        require_equal(
            as.integer(unlist(header[c("V2", "V3", "V4")], use.names = FALSE)),
            c(ncol(matrix), nrow(matrix), nrow(coordinates)), "matrix shape and nonzero count"
        )
        require_close(as.numeric(header$V5), sum(matrix), "matrix sum")
        require_equal(as.integer(genes$V2), seq_len(nrow(matrix)) - 1L, "feature order")
        require_equal(as.integer(cells$V2), seq_len(ncol(matrix)) - 1L, "barcode order")
        require_equal(genes$V3, hex_label(rownames(matrix)), "feature IDs")
        require_equal(genes$V4, hex_label(symbols), "feature symbols")
        require_equal(cells$V3, hex_label(colnames(matrix)), "barcodes")
        require_equal(as.integer(entries$V2), coordinates$j - 1L, "entry cell indices")
        require_equal(as.integer(entries$V3), coordinates$i - 1L, "entry feature indices")
        if (any(abs(coordinates$x) >= 2^53)) {
            stop("R doubles cannot verify the full integer range; use the SciPy oracle")
        }
        require_equal(as.numeric(entries$V4), coordinates$x, "integer count values")
        require_close(as.numeric(genes$V5), Matrix::rowSums(matrix), "feature sums")
        require_equal(as.integer(genes$V6), as.integer(Matrix::rowSums(matrix != 0)),
                      "detected cells per feature")

        if (!seurat_only) {
            sce <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = matrix))
            top_count <- min(50L, nrow(matrix))
            qc <- scuttle::perCellQCMetrics(
                sce, subsets = list(Mito = mask), percent.top = top_count, flatten = FALSE
            )
            top <- qc$percent.top[, 1L] / 100
            mito <- qc$subsets$Mito$percent / 100
            top[qc$sum == 0] <- 0
            mito[qc$sum == 0] <- 0
            require_close(as.numeric(cells$V4), qc$sum, "cell sums")
            require_equal(as.integer(cells$V5), as.integer(qc$detected), "detected features per cell")
            require_close(as.numeric(cells$V6), top, "top-feature fraction", tolerance = 2e-7)
            require_close(as.numeric(cells$V7), mito, "mitochondrial fraction", tolerance = 2e-7)
        }
        message("PASS Seurat matrix", if (!seurat_only) " and scuttle QC", " ", mode, " ", directory)
    }
}

compare(normalizePath(args[1L], mustWork = TRUE), normalizePath(args[2L], mustWork = TRUE))
