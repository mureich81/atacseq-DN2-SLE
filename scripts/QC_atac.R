library(ATACseqQC)
library(ChIPpeakAnno)
library(BSgenome.Hsapiens.UCSC.hg38)
library(TxDb.Hsapiens.UCSC.hg38.knownGene)
library(Rsamtools)
library(GenomicRanges)

bamFile <- "results/bowtie2/merged_library/Healthy_REP1.mLb.clN.sorted.bam"
sampleName <- "Healthy_1"
outPath <- "test_splitBam"
seqlev <- "chr14"

# TSS profile window: 1.5 kb upstream and 0.3 kb downstream.
ups <- 1500
dws <- 300
NTILE <- 101

dir.create(outPath, showWarnings = FALSE, recursive = TRUE)

# Identify optional BAM tags ------------------------------------------------------------

possibleTag <- combn(LETTERS, 2)

possibleTag <- c(paste0(possibleTag[1, ], possibleTag[2, ]),
                 paste0(possibleTag[2, ], possibleTag[1, ]))

bamTop100 <- scanBam(BamFile(bamFile, yieldSize = 100),
                     param = ScanBamParam(tag = possibleTag))[[1]]$tag

tags <- names(bamTop100)[lengths(bamTop100) > 0]

head(tags)

# Read alignments from chromosome 14 only ------------------------------------------------------------

which <- as(seqinfo(Hsapiens)[seqlev], "GRanges")

gal <- readBamFile(bamFile,
                   tag = tags,
                   which = which,
                   asMates = TRUE,
                   bigFile = TRUE)

# Shift alignments to account for Tn5 insertion offsets ------------------------------------------------------------

shiftedBamFile <- file.path(outPath, "shifted.bam")

gal1 <- shiftGAlignmentsList(gal, outbam = shiftedBamFile)

saveRDS(gal1, file = file.path(outPath, paste0(sampleName, "_shifted.rds")))

# Load transcript annotations for chromosome 14 ------------------------------------------------------------

txs <- transcripts(TxDb.Hsapiens.UCSC.hg38.knownGene)

txs <- txs[as.character(seqnames(txs)) == seqlev]

genome <- Hsapiens

# Split fragments by nucleosome-associated length ------------------------------------------------------------

objs <- splitGAlignmentsByCut(gal1, txs = txs,
                              genome = genome, outPath = outPath)

saveRDS(objs, file = file.path(outPath, paste0(sampleName, "_fragment_classes.rds")))

bamFiles <- file.path(
        outPath,
        c("NucleosomeFree.bam",
          "mononucleosome.bam",
          "dinucleosome.bam",
          "trinucleosome.bam")
)

# Define TSSs and estimate library sizes ------------------------------------------------------------

TSS <- promoters(txs, upstream = 0, downstream = 1)

TSS <- unique(TSS)

librarySize <- estLibSize(bamFiles)

# Calculate fragment-class-specific TSS profiles ------------------------------------------------------------

fragmentClasses <- c("NucleosomeFree",
                     "mononucleosome",
                     "dinucleosome",
                     "trinucleosome")

sigs <- enrichedFragments(
        gal = objs[fragmentClasses],
        TSS = TSS,
        librarySize = librarySize,
        seqlev = seqlev,
        TSS.filter = 0.5,
        n.tile = NTILE,
        upstream = ups,
        downstream = dws)

saveRDS(sigs, file = file.path(outPath, paste0(sampleName, "_TSS_profiles.rds")))

# TSS heatmap ------------------------------------------------------------

sigs.log2 <- lapply(sigs, function(x) log2(x + 1))

pdf(file.path(outPath, paste0(sampleName, "_TSS_heatmap.pdf")), width = 10, height = 8)

featureAlignedHeatmap(sigs.log2,
                      reCenterPeaks(TSS, width = ups + dws),
                      zeroAt = 0.5,
                      n.tile = NTILE)

dev.off()

# Average TSS coverage profiles ------------------------------------------------------------

profile <- featureAlignedDistribution(
        sigs,
        reCenterPeaks(TSS, width = ups + dws),
        zeroAt = 0.5,
        n.tile = NTILE,
        type = "l",
        ylab = "Average coverage"
)

# Keep the original signal scale; do not normalize each curve
# independently to 0-1.

pdf(file.path(outPath, paste0(sampleName, "_TSS_profile.pdf")), width = 9, height = 6)

matplot(profile,
        type = "l",
        lty = 1,
        xaxt = "n",
        xlab = "Position relative to TSS",
        ylab = "Average coverage")

axis(side = 1,
     at = seq(0, 100, by = 10) + 1,
     labels = c("-1 kb", "-800", "-600", "-400", "-200",
                "TSS", "200", "400", "600", "800", "+1 kb"),
     las = 2)

abline(v = seq(0, 100, by = 10) + 1,
       lty = 3,
       col = "gray")

legend("topleft",
       legend = fragmentClasses,
       col = seq_along(fragmentClasses),
       lty = 1,
       cex = 0.8)

dev.off()
