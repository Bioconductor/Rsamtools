\name{FaFile}
\Rdversion{1.1}
\docType{class}
\alias{FaFile-class}
\alias{FaFileList-class}
% con/destructors
\alias{FaFile}
\alias{FaFileList}
\alias{open.FaFile}
\alias{close.FaFile }
% accessors
\alias{gzindex}
\alias{gzindex<-}
\alias{gzindex,FaFile-method}
\alias{gzindex<-,FaFile-method}
\alias{gzindex,FaFileList-method}
\alias{gzindex<-,FaFileList-method}
\alias{show,FaFile-method}
\alias{isOpen,FaFile-method}
% methods
\alias{indexFa,FaFile-method}
\alias{scanFaIndex,FaFile-method}
\alias{scanFaIndex,FaFileList-method}
\alias{seqinfo,FaFile-method}
\alias{countFa,FaFile-method}
\alias{scanFa,FaFile,GRanges-method}
\alias{scanFa,FaFile,IntegerRangesList-method}
\alias{scanFa,FaFile,missing-method}
\alias{getSeq,FaFile-method}
\alias{getSeq,FaFileList-method}

\title{Manipulate indexed fasta files.}

\description{

  Use \code{FaFile()} to create a reference to an indexed fasta
  file. The reference remains open across calls to methods, avoiding
  costly index re-loading.

  \code{FaFileList()} provides a convenient way of managing a list of
  \code{FaFile} instances.

}

\usage{

## Constructors

FaFile(file, index=sprintf("\%s.fai", file),
             gzindex=sprintf("\%s.gzi", file))
FaFileList(...)

## Opening / closing

\S3method{open}{FaFile}(con, ...)
\S3method{close}{FaFile}(con, ...)

## accessors; also path(), index()

\S4method{gzindex}{FaFile}(object, asNA=TRUE)
\S4method{gzindex}{FaFileList}(object, asNA=TRUE)
\S4method{isOpen}{FaFile}(con, rw="")

## actions

\S4method{indexFa}{FaFile}(file, ...)

\S4method{scanFaIndex}{FaFile}(file, ...)
\S4method{scanFaIndex}{FaFileList}(file, ..., as=c("GRangesList", "GRanges"))

\S4method{seqinfo}{FaFile}(x)

\S4method{countFa}{FaFile}(file, ...)

\S4method{scanFa}{FaFile,GRanges}(file, param, ...,
    as=c("DNAStringSet", "RNAStringSet", "AAStringSet"))
\S4method{scanFa}{FaFile,IntegerRangesList}(file, param, ...,
    as=c("DNAStringSet", "RNAStringSet", "AAStringSet"))
\S4method{scanFa}{FaFile,missing}(file, param, ...,
    as=c("DNAStringSet", "RNAStringSet", "AAStringSet"))

\S4method{getSeq}{FaFile}(x, param, ...)
\S4method{getSeq}{FaFileList}(x, param, ...)
}

\arguments{

  \item{con, object, x}{An instance of \code{FaFile} or (for \code{gzindex}
    and \code{getSeq}) \code{FaFileList}.}

  \item{file, index, gzindex}{A character(1) vector of the fasta or fasta index
    or bgzip index file path (for \code{FaFile}), or an instance of class
    \code{FaFile} or \code{FaFileList} (for \code{scanFaIndex}, \code{getSeq}).}

  \item{asNA}{logical indicating if missing output should be NA or
    character()}

  \item{param}{An optional \code{\link[GenomicRanges]{GRanges}} or
    \code{\link[IRanges]{IntegerRangesList}} instance to select reads (and
    sub-sequences) for input. See Methods, below.}

  \item{...}{Additional arguments. \itemize{

      \item For \code{FaFileList}, this can either be a single character
      vector of paths to BAM files, or several instances of
      \code{FaFile} objects.

      \item For \code{scanFa,FaFile,missing-method} this can include
      arguemnts to \code{readDNAStringSet} / \code{readRNAStringSet} /
      \code{readAAStringSet} when \code{param} is \sQuote{missing}.

    }
  }

  \item{rw}{Mode of file; ignored.}

  \item{as}{A character(1) vector indicating the type of object to
    return. \itemize{

      \item For \code{scanFaIndex}, default
      \code{\link[GenomicRanges]{GRangesList}}, with index information
      from each file is returned as an element of the list.

      \item For \code{scanFa}, default \code{DNAStringSet}.

    }

  \code{\link[GenomicRanges]{GRangesList}}, index information is
  collapsed across files into the unique index elements.}

}

\section{Objects from the Class}{

  Objects are created by calls of the form \code{FaFile()}.

}

\section{Fields}{

  The \code{FaFile} class inherits fields from the
  \code{\linkS4class{RsamtoolsFile}} class.

}

\section{Functions and methods}{

  \code{FaFileList} inherits methods from
  \code{\link{RsamtoolsFileList}} and \code{\link[S4Vectors]{SimpleList}}.

  Opening / closing:
  \describe{

    \item{open.FaFile}{Opens the (local or remote) \code{path} and
      \code{index} files.  Returns a \code{FaFile} instance.}

    \item{close.FaFile}{Closes the \code{FaFile} \code{con}; returning
      (invisibly) the updated \code{FaFile}. The instance may be
      re-opened with \code{open.FaFile}.}

  }

  Accessors: 
  \describe{

    \item{path}{Returns a character(1) vector of the fasta path name.}

    \item{index}{Returns a character(1) vector of fasta index name
    (minus the '.fai' extension).}

  }

  Methods:
  \describe{

    \item{indexFa}{Visit the path in \code{path(file)} and create an
      index file (with the extension \sQuote{.fai}).}

    \item{scanFaIndex}{Read the sequence names and and widths of
      recorded in an indexed fasta file, returning the information as a
      \code{\link[GenomicRanges]{GRanges}} object.}

    \item{seqinfo}{Consult the index file for defined sequences
      (\code{seqlevels()}) and lengths (\code{seqlengths()}).}

    \item{countFa}{Return the number of records in the fasta file.}

    \item{scanFa}{Return the sequences indicated by \code{param} as a
      \code{\link[Biostrings]{DNAStringSet}} instance. \code{seqnames(param)}
      selects the sequences to return; \code{start(param)} and
      \code{end{param}} define the (1-based) region of the sequence to
      return. Values of \code{end(param)} greater than the width of the
      sequence cause an error; use \code{seqlengths(FaFile(file))} to
      discover sequence widths. When \code{param} is missing, all
      records are selected. When \code{length(param)==0} no records are
      selected.}

    \item{getSeq}{Returns the sequences indicated by \code{param} from
      the indexed fasta file(s) of \code{file}.

      For the \code{FaFile} method, the return type is a
      \code{DNAStringSet}. The \code{getSeq,FaFile} and
      \code{scanFa,FaFile,GRanges} methods differ in that \code{getSeq}
      will reverse complement sequences selected from the minus strand.

      For the \code{FaFileList} method, the \code{param} argument must
      be a \code{\link[GenomicRanges]{GRangesList}} of the same length
      as \code{file}, creating a one-to-one mapping between the ith element
      of \code{file} and the ith element of \code{param}; the return type
      is a \code{SimpleList} of \code{DNAStringSet} instances, with
      elements of the list in the same order as the input elements.}

    \item{show}{Compactly display the object.}

  }

}
\author{Martin Morgan}

\examples{

fl <- system.file("extdata", "ce2dict1.fa", package="Rsamtools",
                  mustWork=TRUE)
fa <- open(FaFile(fl))                   # open
countFa(fa)
(idx <- scanFaIndex(fa))
(dna <- scanFa(fa, param=idx[1:2]))
ranges(idx) <- narrow(ranges(idx), -10)  # last 10 nucleotides
(dna <- scanFa(fa, param=idx[1:2]))

}

\keyword{classes}

