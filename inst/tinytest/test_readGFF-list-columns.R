## Multi-value GFF3 attributes (e.g. Parent, Alias) must be CharacterList
## columns, not ordinary lists, with an empty element where the tag is absent.

gff <- tempfile(fileext = ".gff3")
writeLines(
    c(
        "##gff-version 3",
        "chr1\t.\tgene\t1\t100\t.\t+\t.\tID=g1;Alias=a%2C1,a2",
        "chr1\t.\tmRNA\t1\t100\t.\t+\t.\tID=t1;Parent=g1",
        "chr1\t.\texon\t1\t50\t.\t+\t.\tID=e1;Parent=t1,t2"
    ),
    gff
)

df <- readGFF(gff, version = "3")
expect_true(is(df[["Alias"]], "CharacterList"))
expect_true(is(df[["Parent"]], "CharacterList"))
expect_identical(
    as.list(df[["Alias"]]),
    list(c("a,1", "a2"), character(0), character(0))
)
expect_identical(
    as.list(df[["Parent"]]),
    list(character(0), "g1", c("t1", "t2"))
)

## without URL-decoding
raw <- readGFF(gff, version = "3", raw_data = TRUE)
expect_false(is.list(raw[["Parent"]]))

gr <- BiocIO::import(gff)
expect_true(is(S4Vectors::mcols(gr)[["Parent"]], "CharacterList"))

## list columns survive a round trip through export()
out <- tempfile(fileext = ".gff3")
BiocIO::export(gr, out)
expect_identical(
    as.list(S4Vectors::mcols(BiocIO::import(out))[["Parent"]]),
    as.list(S4Vectors::mcols(gr)[["Parent"]])
)
