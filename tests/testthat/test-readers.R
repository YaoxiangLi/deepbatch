# The files in inst/extdata are small invented files that follow the layout of each tool.
ex <- function(...) system.file("extdata", ..., package = "deepbatch", mustWork = TRUE)
raw <- function(se) as.matrix(SummarizedExperiment::assay(se, 1L))
cols <- function(se) as.data.frame(SummarizedExperiment::colData(se), optional = TRUE)
rows <- function(se) as.data.frame(SummarizedExperiment::rowData(se), optional = TRUE)
newFolder <- function() {
    path <- tempfile()
    dir.create(path)
    path
}
text <- function(..., name = "x.csv") {
    path <- file.path(newFolder(), name)
    writeLines(c(...), path, useBytes = TRUE)
    path
}

test_that("readers give the same tables as the Python package", {
    skip_if_not_installed("readxl")
    skip_if_not_installed("rhdf5")
    python <- jsonlite::fromJSON(test_path("fixtures", "readers.json"))
    read <- list(
        excel = readOmicsTable(ex("table.xlsx"), sheet = "Data"),
        fragpipe = readFragPipe(ex("fragpipe.tsv")),
        fragpipe_counts = readFragPipe(ex("fragpipe.tsv"), quantity = "Spectral Count"),
        spectronaut = readSpectronaut(ex("spectronaut.tsv")),
        proteome_discoverer = readProteomeDiscoverer(ex("proteome_discoverer.txt")),
        proteome_discoverer_excel = readProteomeDiscoverer(ex("proteome_discoverer.xlsx"), "Abundances (Normalized)"),
        skyline = readSkyline(ex("skyline.csv")),
        skyline_molecules = readSkyline(ex("skyline_molecules.csv")),
        msstats = readSkyline(ex("msstats.csv")),
        mzmine = readMzmine(ex("mzmine.csv")),
        mzmine_modular = readMzmine(ex("mzmine_modular.csv"), quantity = "height"),
        xcms = readXcms(ex("xcms.csv")),
        progenesis = readProgenesis(ex("progenesis.csv")),
        featurecounts = readFeatureCounts(ex("featurecounts.txt")),
        star = readStar(ex("star"), strand = "reverse"),
        htseq = readHtseq(ex("htseq")),
        salmon = readSalmon(ex("salmon")),
        salmon_genes = readSalmon(ex("salmon"), ex("salmon", "tx2gene.csv")),
        tenx_h5 = read10xH5(ex("tenx.h5")),
        tenx_folder = read10xMtx(ex("tenx_multiome"), featureType = "Gene Expression"),
        tenx_atac = read10xMtx(ex("tenx_atac")),
        biom_json = readBiom(ex("table_json.biom")),
        biom_hdf5 = readBiom(ex("table_hdf5.biom")),
        qiime2 = readBiom(ex("qiime2", "feature-table.tsv"), ex("qiime2", "taxonomy.tsv"),
            ex("qiime2", "metadata.tsv")))
    expect_identical(names(read), names(python))
    for (name in names(read)) {
        se <- read[[name]]
        py <- python[[name]]
        expect_identical(SummarizedExperiment::assayNames(se), "raw", info = name)
        expect_identical(dimnames(raw(se)), list(py$features, py$samples), info = name)
        expect_equal(unname(raw(se)), py$x, tolerance = 1e-14, info = name)
        expect_equal(as.list(cols(se)), py$obs, tolerance = 1e-14, info = name)
        expect_equal(as.list(rows(se)), py$info, tolerance = 1e-14, info = name)
    }
})

test_that("tables may use other separators, decimal commas and gzip", {
    want <- matrix(c(1.5, NA, 2, 4), 2L, dimnames = list(c("g1", "g2"), c("a", "b")))
    for (lines in list(c("id,a,b", "g1,1.5,2", "g2,,4"), c("id\ta\tb", "g1\t1.5\t2", "g2\tNA\t4"),
        c("id\ta\tb", "g1\t\"1.5\"\t2", "g2\tNA\t4"), # Quoted cells next to missing ones.
        c("id;a;b", "g1;1,5;2", "g2;NaN;4"), c("\ufeff\"id\";\"a\";\"b\"", "\"g1\";\"1,5\";\"2\"", "\"g2\";\"\";\"4\""),
        c("\"a\",\"b\"", "\"g1\",1.5,2", "\"g2\",NA,4"))) {
        path <- text(lines, name = "x.txt")
        expect_equal(raw(readOmicsTable(path)), want)
        zipped <- paste0(path, ".gz")
        con <- gzfile(zipped, "w")
        writeLines(lines, con, useBytes = TRUE)
        close(con)
        expect_equal(raw(readOmicsTable(zipped)), want)
    }
    expect_error(readOmicsTable(text("id,gene,a,b", "1,G1,1,2", "2,G2,3,<5")),
        "Non-numeric values in: gene, b, for example 'G1'")
    # A comma can also stand between thousands.
    expect_error(readOmicsTable(text("id\ta\tb", "g1\t5\t1,234", "g2\t7\t999")), "in: b, for example '1,234'")
    se <- readOmicsTable(text("id\ta\tb", "g1\t5\t1,234", "g2\t1,5E+07\t0,999"))
    expect_equal(unname(raw(se)), matrix(c(5, 1.5e7, 1.234, 0.999), 2L))
})

test_that("samples can be in rows, and metadata is matched by name", {
    meta <- text("sample\tbatch", "a\t1", "b\t2", "c\t3")
    se <- readOmicsTable(text("note,sample,g1,g1", "1,b,1,2", "2,a,3,4"), meta, samples = "rows", idColumn = "sample")
    expect_equal(raw(se), matrix(c(1, 1, 2, 2, 3, 4), 3L, dimnames = list(c("note", "g1", "g1.1"), c("b", "a"))))
    expect_equal(se$batch, c(2, 1))
    expect_error(readOmicsTable(text("id,a,z", "g1,1,2"), meta), "No metadata for 1 samples, for example: z")
    expect_error(readOmicsTable(text("id,a", "g1,1"), idColumn = "name"), "No column 'name'. This file has: id, a")
})

test_that("a Progenesis file may have one kind of abundance and a byte-order mark", {
    rows <- c("\ufeff,,Raw abundance,,", ",,A,B,Tags", "Compound,m/z,S1,S2,Checked", "1.5_120.1m/z,120.1,5,0,False")
    se <- readProgenesis(text(rows), quantity = "Raw abundance")
    expect_equal(raw(se), matrix(c(5, NA), 1L, dimnames = list("1.5_120.1m/z", c("S1", "S2"))))
    expect_identical(se$class, c("A", "B"))
    expect_error(readProgenesis(text(rows)), "This file has: Raw abundance")
})

test_that("wrong files name the columns looked for", {
    path <- text("some,table", "a,b")
    for (case in list(list(readMaxQuant, "Majority protein IDs"), list(readDiann, "Protein.Group"),
        list(readFragPipe, "Protein ID"), list(readSpectronaut, "PG.ProteinGroups"),
        list(readProteomeDiscoverer, "Accession"), list(readSkyline, "Replicate Name"), list(readMsdial, "Class"),
        list(readMzmine, "row ID"), list(readXcms, "mzmed"), list(readProgenesis, "Compound"),
        list(readFeatureCounts, "Geneid"), list(readStar, "N_unmapped"), list(readSalmon, "NumReads"),
        list(readBiom, "#OTU ID"), list(readHtseq, "gene names")))
        expect_error(case[[1L]](path), case[[2L]], fixed = TRUE)
    expect_error(readFragPipe(ex("fragpipe.tsv"), "Unique Intensity"),
        "This file has: Spectral Count, Intensity, MaxLFQ Intensity")
    expect_error(readSpectronaut(text("R.FileName\tPG.ProteinGroups\tPG.Quantity", "A_1\tP1\t5")),
        "They look like '[1] A1.raw.PG.Quantity'.", fixed = TRUE)
    expect_error(readXcms(ex("xcms.csv"), samples = "S9"), "No column 'S9'")
    expect_error(readBiom("table.qza"), "qiime tools export")
})

test_that("sample files can come as a folder, a vector or a named vector", {
    files <- c(ex("star", "B_1_ReadsPerGene.out.tab"), ex("star", "A_1_ReadsPerGene.out.tab"))
    expect_identical(colnames(readStar(files)), c("B_1", "A_1"))
    expect_identical(colnames(readStar(c(x = files[2L]))), "x")
    expect_error(readStar(files[c(1L, 1L)]), "distinct")
    expect_error(readStar(newFolder()), "No files")
    expect_warning(readStar(files, strand = "forward"), "strand = \"reverse\"", fixed = TRUE)
    turned <- text(rev(readLines(files[1L])), name = "C_1_ReadsPerGene.out.tab")
    expect_equal(unname(raw(readStar(c(files[1L], turned)))), matrix(c(200, 0, 100), 3L, 2L))
    other <- text(sub("G3", "G4", readLines(files[1L])), name = "C_1_ReadsPerGene.out.tab")
    expect_error(readStar(c(files, other)), "B_1 and C_1 list different features")
    # One HTSeq table with a header, gene names and several samples.
    path <- text("\tname\tA_1.bam\tB_1.bam", "G1\tONE\t5\t6", "G2\t\t0\t1", "__no_feature\t\t2\t3", name = "all.tsv")
    se <- readHtseq(path)
    expect_equal(raw(se), matrix(c(5, 0, 6, 1), 2L, dimnames = list(c("G1", "G2"), c("A_1", "B_1"))))
    expect_equal(se$no_feature, c(2, 3))
})

test_that("metadata is added to what a BIOM file says about the samples", {
    se <- readBiom(ex("table_json.biom"), metadata = text("id,age", "S3,5", "S1,3", "S2,4"))
    expect_equal(as.list(cols(se)), list(site = c("gut", "gut", "skin"), age = c(3, 4, 5)))
    se <- readBiom(ex("table_json.biom"), metadata = text("id,age,site", "S3,5,a", "S1,3,b", "S2,4,c"))
    expect_equal(as.list(cols(se)), list(age = c(3, 4, 5), site = c("b", "c", "a")))
    dense <- gsub("[[0, 0, 12], [0, 2, 3], [1, 1, 40]]", "[[12, 0, 3], [0, 40, 0]]",
        sub("\"sparse\"", "\"dense\"", readLines(ex("table_json.biom"))), fixed = TRUE)
    expect_equal(raw(readBiom(text(dense))), raw(se))
})

test_that("transcripts without a gene are reported", {
    pairs <- data.frame(tx = c("T1.1", "T2.3"), gene = c("G1", "G2"))
    expect_warning(se <- readSalmon(ex("salmon"), pairs), "1 of 3 transcripts are not in tx2gene")
    expect_equal(raw(se), matrix(c(60, 40, 120, 79), 2L, dimnames = list(c("G1", "G2"), c("A_1", "B_1"))))
    expect_error(readSalmon(ex("salmon"), data.frame("X", "G1")), "No transcript is in tx2gene")
})

test_that("10x folders with sample names and older files are read", {
    skip_if_not_installed("Matrix")
    folder <- newFolder()
    copy <- function(name) {
        con <- gzfile(file.path(folder, paste0("GSM1_", name, ".gz")), "w")
        on.exit(close(con))
        writeLines(readLines(ex("tenx_multiome", name)), con)
    }
    copy("matrix.mtx")
    copy("barcodes.tsv")
    writeLines(c("ENSG01\tONE", "ENSG02\tTWO", "ENSG03\tTHREE"), file.path(folder, "GSM1_genes.tsv"))
    se <- read10xMtx(folder, prefix = "GSM1_")
    expect_s4_class(SummarizedExperiment::assay(se), "dgCMatrix")
    expect_equal(raw(se), matrix(c(5, 0, 2, 0, 7, 0), 3L,
        dimnames = list(c("ENSG01", "ENSG02", "ENSG03"), c("AAAC-1", "AAAG-1"))))
    expect_error(read10xMtx(folder), "prefix")
    writeLines("ENSG01\tONE", file.path(folder, "GSM1_genes.tsv"))
    expect_error(read10xMtx(folder, "GSM1_"), "3 rows and 2 columns, but the folder lists 1 features and 2 cells")
    expect_error(read10xMtx(ex("tenx_multiome"), featureType = "Antibody Capture"),
        "This file has: Gene Expression, Peaks")

    skip_if_not_installed("rhdf5")
    path <- file.path(folder, "old.h5")
    rhdf5::h5createFile(path)
    for (genome in c("hg19", "mm10")) {
        rhdf5::h5createGroup(path, genome)
        part <- list(data = if (genome == "hg19") 5L else 7L, indices = 1L, indptr = c(0L, 0L, 1L), shape = c(2L, 2L),
            barcodes = c("c1", "c2"), genes = c("E1", "E2"), gene_names = c("ONE", "TWO"))
        for (n in names(part)) rhdf5::h5write(part[[n]], path, paste0(genome, "/", n))
    }
    expect_error(read10xH5(path), "hg19, mm10")
    expect_equal(raw(read10xH5(path, genome = "mm10")),
        matrix(c(0, 0, 0, 7), 2L, dimnames = list(c("E1", "E2"), c("c1", "c2"))))
})

test_that("peaks that overlap across runs are merged", {
    skip_if_not_installed("Matrix")
    run <- function(peaks, x) SummarizedExperiment::SummarizedExperiment(
        list(raw = matrix(x, length(peaks), dimnames = list(peaks, c("a", "b")))))
    one <- run(c("chr1:0-100", "chr1:150-200", "chr2:0-50"), c(1, 2, 3, 4, 5, 6))
    two <- run(c("chr1:90-160", "chr1:160-170", "chr3:0-50"), c(1, 1, 9, 2, 0, 9))
    # The peaks on chr1 chain into one region; chr2 and chr3 have peaks in one run only.
    m <- mergePeaks(list(x = one, y = two))
    expect_equal(raw(m), matrix(c(3, 9, 2, 2), 1L, dimnames = list("chr1:0-200", c("x_a", "x_b", "y_a", "y_b"))))
    expect_identical(m$batch, c("x", "x", "y", "y"))
    expect_error(mergePeaks(list(run("chr1:0-5", 1:2), run("chr9:0-5", 1:2))), "genome build")
    expect_error(mergePeaks(list(run("gene", 1:2), run("chr9:0-5", 1:2))), "chr1:100-200")
})

test_that("FCS files become one table on the linear scale", {
    skip_if_not_installed("flowCore")
    se <- readFcs(ex("fcs"))
    top <- 10^(4 * 1023 / 1024)
    # FSC has a gain of 2, CD3 and IFN-gamma have log amplifiers, and the time step is 0.1 seconds. The second file has
    # the channels in another order.
    expect_equal(raw(se), matrix(c(50, 1, 100, 0, 100, 10, 10, 1, 150, 100, 1, 2, 200, 1000, top, 3, 500, 100, 10, 0.5,
        450, top, 1, 0.6), 4L, dimnames = list(c("FSC-A", "CD3", "IFN\u03b3", "Time"),
        c(paste0("tube_1_", 1:4), "tube_2_1", "tube_2_2"))), tolerance = 1e-12)
    expect_identical(se$file, rep(c("tube_1", "tube_2"), c(4L, 2L)))
    expect_identical(rows(se)$channel, c("FSC-A", "FL1-H", "FL2-H", "Time"))
    expect_identical(raw(readFcs(ex("fcs"), events = 2)), raw(se)[, c(1L, 3L, 5L, 6L)])
    folder <- newFolder()
    bytes <- readBin(ex("fcs", "tube_1.fcs"), "raw", 1e4)
    writeBin(bytes, file.path(folder, "a.fcs"))
    at <- grepRaw("FL2-H", bytes, fixed = TRUE)
    bytes[at + 2L] <- charToRaw("3")
    writeBin(bytes, file.path(folder, "b.fcs"))
    expect_error(readFcs(folder), "b and a differ in: FL2-H, FL3-H")
    expect_error(readFcs(text("not an FCS file", name = "c.fcs")), "c.fcs cannot be read")
})

counts <- matrix(c(5, 0, 1, 0, 7, 2), 2L, byrow = TRUE, dimnames = list(c("g1", "g2"), c("s1", "s2", "s3")))
meta <- data.frame(batch = c("a", "a", "b"), row.names = colnames(counts))
info <- data.frame(symbol = c("ONE", "TWO"), row.names = rownames(counts))
converted <- function(se, x = counts, m = meta, i = info) {
    expect_s4_class(se, "SummarizedExperiment")
    expect_equal(raw(se), x)
    expect_equal(cols(se)[names(m)], m)
    if (!is.null(i)) expect_equal(rows(se)[names(i)], i)
}

test_that("ExpressionSet and DGEList objects convert", {
    skip_if_not_installed("Biobase")
    converted(fromObject(Biobase::ExpressionSet(counts, Biobase::AnnotatedDataFrame(meta),
        Biobase::AnnotatedDataFrame(info))))
    skip_if_not_installed("edgeR")
    se <- fromObject(edgeR::DGEList(counts, samples = meta, genes = info))
    converted(se)
    expect_equal(se$lib.size, c(5, 7, 3))
    converted(fromObject(edgeR::DGEList(counts, samples = meta)), i = NULL)
})

test_that("SummarizedExperiment objects can put another assay first", {
    se <- SummarizedExperiment::SummarizedExperiment(list(counts = counts, logged = log1p(counts)), colData = meta,
        rowData = info)
    converted(fromObject(se))
    converted(fromObject(se, "logged"), log1p(counts))
    expect_error(fromObject(se, "tpm"), "Choose assay from: counts, logged")
    expect_error(fromObject(counts), "not 'matrix'")
})

test_that("Seurat objects convert, also with split layers", {
    skip_if_not_installed("SeuratObject")
    sparse <- methods::as(counts, "CsparseMatrix")
    x <- SeuratObject::CreateSeuratObject(sparse, meta.data = meta)
    converted(fromObject(x), i = NULL)
    x[["RNA"]] <- split(x[["RNA"]], x$batch)
    expect_gt(length(SeuratObject::Layers(x)), 1L)
    converted(fromObject(x), i = NULL)
    x[["ADT"]] <- SeuratObject::CreateAssayObject(sparse * 2)
    converted(fromObject(x, assay = "ADT"), counts * 2, i = NULL)
    expect_error(fromObject(x, assay = "ATAC"), "Choose assay from: RNA, ADT")
    expect_error(fromObject(x, layer = "scaled"), "Choose layer from: counts")
})

test_that("phyloseq objects convert in both orientations", {
    skip_if_not_installed("phyloseq")
    taxa <- phyloseq::tax_table(matrix(c("Firmicutes", "Bacteroidetes"), 2L, dimnames = list(c("g1", "g2"), "Phylum")))
    for (byRow in c(TRUE, FALSE)) {
        otu <- phyloseq::otu_table(if (byRow) counts else t(counts), taxa_are_rows = byRow)
        se <- fromObject(phyloseq::phyloseq(otu, taxa, phyloseq::sample_data(meta)))
        converted(se, i = NULL)
        expect_identical(rows(se)$Phylum, c("Firmicutes", "Bacteroidetes"))
    }
    expect_equal(raw(fromObject(phyloseq::phyloseq(otu, taxa))), counts)
})

test_that("one assay of a MultiAssayExperiment converts with the sample table", {
    skip_if_not_installed("MultiAssayExperiment")
    rna <- counts
    colnames(rna) <- paste0("rna", 1:3)
    protein <- SummarizedExperiment::SummarizedExperiment(list(x = counts[, 3:2] / 2), rowData = info)
    colnames(protein) <- c("p3", "p2")
    map <- MultiAssayExperiment::listToMap(list(RNA = data.frame(primary = colnames(counts), colname = colnames(rna)),
        Protein = data.frame(primary = c("s3", "s2"), colname = c("p3", "p2"))))
    x <- MultiAssayExperiment::MultiAssayExperiment(list(RNA = rna, Protein = protein), meta, map)
    converted(fromObject(x, "RNA"), rna, data.frame(meta, row.names = colnames(rna)), NULL)
    half <- counts[, 3:2] / 2
    colnames(half) <- c("p3", "p2")
    converted(fromObject(x, "Protein"), half, data.frame(batch = c("b", "a"), row.names = c("p3", "p2")))
    expect_error(fromObject(x), "Choose assay from: RNA, Protein")
})

test_that("h5ad files convert", {
    skip_if_not_installed("Matrix")
    skip_if_not_installed("rhdf5")
    x <- matrix(c(5, 0, 0, 7, 1, 2), 2L, dimnames = list(c("ENSG01", "ENSG02"), c("c1", "c2", "c3")))
    se <- fromObject(ex("cells.h5ad"))
    expect_equal(raw(se), x)
    expect_identical(se$batch, factor(c("a", "a", "b")))
    expect_identical(rows(se)$symbol, c("ONE", "TWO"))
    x[] <- c(0.5, -1, 0, 1, 0.25, 0)
    expect_equal(raw(fromObject(ex("cells.h5ad"), layer = "scaled")), x)
    expect_error(fromObject(ex("cells.h5ad"), layer = "counts"), "Choose layer from: scaled")
})

test_that("a table written by write.csv() can be read again", {
    m <- matrix(c(1.5, 2, 3, 4), 2, dimnames = list(c("g1", "g2"), c("a", "b")))
    files <- c(tempfile(fileext = ".csv"), tempfile(fileext = ".csv"))
    write.csv(m, files[1])
    write.csv(data.frame(batch = 1:2, row.names = c("b", "a")), files[2])
    se <- readOmicsTable(files[1], files[2])
    expect_equal(SummarizedExperiment::assay(se), m)
    expect_identical(se$batch, 2:1)
})
