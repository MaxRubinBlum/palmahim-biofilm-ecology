library(vegan)

set.seed(42)

out <- paste0(
    "/media/bioinf/C_12TB/26_biofilms/",
    "revision/singlem"
)

dest <- file.path(out, "beta_diversity")

meta <- read.delim(
    file.path(dest, "sample_metadata.tsv")
)

rownames(meta) <- meta$Sample

alpha <- read.delim(
    file.path(out, "rarefaction", "sample_rarefaction.tsv")
)

# --------------------------------------------------
# Alpha diversity
# --------------------------------------------------

cat("\nALPHA DIVERSITY\n")

for (depth in c(1000, 2000)) {
    for (hits in c(1, 2, 5)) {

        a <- subset(
            alpha,
            Depth == depth & Minimum_hits == hits
        )

        a <- subset(
            a,
            Substrate %in%
                c("Carbonate", "Plastic", "Shark_egg", "ARMS")
        )

        cat("\nDepth:", depth, "Minimum hits:", hits, "\n")

        print(
            kruskal.test(Median_Shannon ~ Substrate, data=a)
        )

        cp <- subset(
            a, Substrate %in% c("Carbonate", "Plastic")
        )

        print(
            wilcox.test(
                Median_Shannon ~ Substrate,
                data=cp,
                exact=TRUE
            )
        )
    }
}

# --------------------------------------------------
# Beta diversity
# --------------------------------------------------

cat("\nBETA DIVERSITY\n")

for (hits in c(1, 2, 5)) {

    m <- as.matrix(
        read.delim(
            file.path(
                dest,
                paste0("bray_mean_min", hits, ".tsv")
            ),
            row.names=1,
            check.names=FALSE
        )
    )

    stopifnot(identical(rownames(m), colnames(m)))

    # PCoA including all samples.
    # Square-root Bray-Curtis distances.
    d <- as.dist(sqrt(m))

    ord <- wcmdscale(d, k=2, eig=TRUE)

    coords <- data.frame(
        Sample=rownames(ord$points),
        PC1=ord$points[,1],
        PC2=ord$points[,2]
    )

    coords$Substrate <- meta[
        coords$Sample, "Substrate"
    ]

    write.table(
        coords,
        file.path(dest, paste0("PCoA_min", hits, ".tsv")),
        sep="\t", row.names=FALSE, quote=FALSE
    )

    cat("\nMinimum hits:", hits, "\n")
    cat("PCoA axis variance (%):\n")

    print(
        100 * ord$eig[1:2] /
        sum(ord$eig[ord$eig > 0])
    )

    comparisons <- list(
        Replicated_substrates=c(
            "Carbonate", "Plastic", "Shark_egg", "ARMS"
        ),
        Carbonate_vs_plastic=c("Carbonate", "Plastic")
    )

    for (comparison in names(comparisons)) {

        md <- meta[
            meta$Substrate %in% comparisons[[comparison]],
            , drop=FALSE
        ]

        md$Substrate <- factor(md$Substrate)

        ds <- as.dist(
            m[md$Sample, md$Sample]
        )

        cat("\n", comparison, "\n")

        cat("\nPERMANOVA\n")

        print(
            adonis2(
                ds ~ Substrate,
                data=md,
                permutations=9999,
                sqrt.dist=TRUE
            )
        )

        cat("\nPERMDISP\n")

        bd <- betadisper(
            ds,
            md$Substrate,
            type="median",
            bias.adjust=TRUE,
            sqrt.dist=TRUE
        )

        print(
            permutest(bd, permutations=9999)
        )
    }
}

cat("\nSoftware versions\n")
sessionInfo()
