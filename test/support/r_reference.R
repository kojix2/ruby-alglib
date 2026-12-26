decode_vector <- function(value) {
  if (!length(value)) return(numeric())
  unlist(lapply(value, decode), use.names = FALSE)
}

decode <- function(value) {
  if (is.null(value)) return(NA)
  if (!is.list(value)) return(value)

  elements <- value[[1L]]
  switch(names(value)[[1L]],
    "$number" = switch(elements, "NaN" = NaN, "Inf" = Inf, "-Inf" = -Inf),
    "$complex" = complex(real = decode(elements[[1L]]), imaginary = decode(elements[[2L]])),
    "$vector" = decode_vector(elements),
    "$matrix" = matrix(
      decode_vector(unlist(elements, recursive = FALSE, use.names = FALSE)),
      nrow = length(elements), ncol = length(elements[[1L]]), byrow = TRUE
    ),
    "$list" = lapply(elements, decode),
    stop("Unsupported Ruby reference input")
  )
}

encode_scalar <- function(value) {
  if (is.complex(value)) {
    real <- encode_scalar(Re(value))
    imaginary <- encode_scalar(Im(value))
    if (is.null(real) || is.null(imaginary)) return(NULL)
    return(list("$complex" = list(real, imaginary)))
  }
  if (is.double(value) && (is.nan(value) || is.infinite(value))) {
    return(list("$number" = as.character(value)))
  }
  if (is.na(value)) return(NULL)
  value
}

encode <- function(value, vector = FALSE) {
  if (is.null(value)) return(NULL)
  if (is.matrix(value)) {
    return(lapply(seq_len(nrow(value)), function(row) encode(value[row, ], vector = TRUE)))
  }
  if (is.list(value)) return(lapply(value, encode))
  if (!is.atomic(value) || !is.null(dim(value))) stop("Unsupported R reference result")

  elements <- lapply(as.vector(value), encode_scalar)
  if (!vector && length(elements) == 1L) elements[[1L]] else elements
}

request <- jsonlite::fromJSON(paste(readLines(file("stdin"), warn = FALSE), collapse = "\n"), simplifyVector = FALSE)
environment <- list2env(lapply(request$variables, decode), parent = parent.env(globalenv()))
result <- eval(parse(text = request$code), envir = environment)
jsonlite::write_json(encode(result), commandArgs(trailingOnly = TRUE)[[1L]],
                     auto_unbox = TRUE, digits = 17, null = "null")
