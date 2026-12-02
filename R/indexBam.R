setMethod(indexBam, "character",
          function(files, ...)
{
    files <- .normalizePath(files)
    vapply(files, function(file) .Call(.index_bam, file), character(1))
})
