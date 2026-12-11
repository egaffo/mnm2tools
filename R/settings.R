## The settings of a miR&moRe2 run: version, parameters, tool versions.

## The parameters of miR&moRe2 and their defaults, as SCons stores them (the
## str() of the value), from lib/parameters.py of miR&moRe2 v0.4.0. v0.3.0
## has the same parameters and defaults, except HAIRPINS_DIR (new in v0.4.0).
mnm2_default_parameters <- data.frame(
    name = c("META", "CPUS", "ADAPTER", "QUALITY_ENCODING",
             "MULTIPLE_GENOMIC_HITS_THRESHOLD", "MIN_COUNT",
             "ALLOWED_OVERHANG", "ALLOWED_OVERHANG_MORNA", "EXACT",
             "SHORTER_OR_LONGER", "MIS_1", "MIS_2", "FIVE_PRIME",
             "THREE_PRIME", "MIN_MORNA_LEN", "EXTENDED_N",
             "NEW_RNA_OBJECT_THRESHOLD", "SISTER_OVERHANG_LEN",
             "SISTER_MATCHES_THRESHOLD", "SPECIES", "MAX_LEN_FILTER",
             "MIN_LEN_FILTER", "MEAN_QUAL_FILTER", "GENOME",
             "PRECURSORS_FASTA", "GFF_FILE", "CHRM_PREFIX_TO_REMOVE",
             "MRD_SCORE_THRESHOLD", "BOWTIE_GENOME_INDEX", "HAIRPINS_DIR",
             "PREDICT_NOVEL_PREMIRS", "GENE_ANNOTATION", "NM_BOWTIE_PARAMS",
             "NOADAPTER", "TRIMMER", "CUTADAPT_EXTRA_PARAMS", "NON_MIRNAS",
             "MORFILTER"),
    value = c("meta.csv", "1", "truseq", "phred",
              "5", "10",
              "3", "3", "0",
              "1", "2", "3", "5",
              "6", "18", "30",
              "4", "3",
              "14", "hsa", "30",
              "15", "30", "hg38.fa",
              "hairpins.fa.gz", "hsa.gff3", "''",
              "50", "", "",
              "False", "", "-n 0 -l 26 -e 70 --best --strata -k 5 -m 5 --mm",
              "False", "cutadapt", "", "False",
              "conservative"))

run_info_name <- "mirandmore_run.json"

## The settings of a run, for metadata(): list(mnm2_version, parameters,
## tools). From results/mirandmore_run.json when the run wrote it, otherwise
## from vars.py and the defaults.
read_mnm2_settings <- function(vars_file, results_dir, mnm2_version) {
    run_file <- file.path(results_dir, run_info_name)
    if (file.exists(run_file)) {
        settings <- read_run_info(run_file)
        if (!is.na(mnm2_version) &&
            !identical(mnm2_version, settings$mnm2_version)) {
            warning("mnm2_version '", mnm2_version, "' ignored: ", run_file,
                    " says '", settings$mnm2_version, "'", call. = FALSE)
        }
        return(settings)
    }
    vars <- if (file.exists(vars_file)) {
        parse_vars_py(readLines(vars_file), vars_file)
    } else {
        character()
    }
    params <- mnm2_default_parameters
    params$source <- rep("default", nrow(params))
    set <- match(names(vars), params$name)
    params$value[set[!is.na(set)]] <- vars[!is.na(set)]
    params$source[set[!is.na(set)]] <- "vars.py"
    extra <- names(vars)[is.na(set)]
    if (length(extra) > 0) {
        params <- rbind(params,
                        data.frame(name = extra, value = unname(vars[extra]),
                                   source = "vars.py"))
    }
    list(mnm2_version = mnm2_version, parameters = params,
         tools = character())
}

## The sample table of a run: its META parameter (`params`, as in
## metadata()$parameters), relative to the project directory as the pipeline
## reads it; meta.csv when META is not known
run_meta_file <- function(params, project_dir) {
    meta <- params$value[params$name == "META"]
    if (length(meta) != 1 || is.na(meta) || !nzchar(meta)) meta <- "meta.csv"
    meta <- path.expand(meta)
    if (grepl("^(/|[A-Za-z]:[/\\\\])", meta)) meta
    else file.path(project_dir, meta)
}

read_run_info <- function(file) {
    info <- jsonlite::fromJSON(file, simplifyVector = FALSE)
    if (!is.list(info) || !identical(info$kind, "run")) {
        stop(file, ": not a miR&moRe2 run file", call. = FALSE)
    }
    as_chr <- function(x) {
        vapply(x, function(v) if (is.null(v)) NA_character_
                              else as.character(v), "")
    }
    values <- as_chr(info$parameters)
    sources <- as_chr(info$parameter_sources)
    version <- info$mirandmore_version
    list(mnm2_version = if (is.null(version)) NA_character_
                        else as.character(version),
         parameters = data.frame(name = names(values),
                                 value = unname(values),
                                 source = unname(sources[names(values)])),
         tools = if (length(info$tools) > 0) as_chr(info$tools)
                 else character())
}

## The upper-case names that vars.py sets (the parameters), with their values
## as SCons sees them (str() of the Python value). vars.py is Python: this
## evaluates assignments of string and number literals, True, False, None,
## names set earlier, parentheses and + (and adjacent strings). Statements
## it cannot evaluate give a warning, and NA for an upper-case name.
parse_vars_py <- function(lines, file = "vars.py") {
    tokens <- tokenize_python(paste(lines, collapse = "\n"))
    env <- list()
    failed <- character()
    for (stmt in split_statements(tokens)) {
        ok <- length(stmt) >= 3 && stmt[[1]]$type == "name" &&
            stmt[[2]]$type == "op" && stmt[[2]]$text == "="
        name <- if (ok) stmt[[1]]$text else NA_character_
        val <- if (ok) eval_python_expr(stmt[-(1:2)], env) else NULL
        if (is.null(val)) {
            failed <- c(failed, paste(vapply(stmt, `[[`, "", "text"),
                                      collapse = " "))
            if (!is.na(name)) env[[name]] <- list(type = "unknown",
                                                  value = NA_character_)
        } else {
            env[[name]] <- val
        }
    }
    if (length(failed) > 0) {
        warning(file, ": statements not understood (their parameters are ",
                "NA): ", paste(failed, collapse = " | "), call. = FALSE)
    }
    env <- env[grepl("^[A-Z][A-Z0-9_]*$", names(env))]
    vapply(env, function(v) python_str(v), "")
}

python_str <- function(v) {
    switch(v$type,
           str = v$value,
           num = v$value,
           const = v$value,
           NA_character_)
}

tokenize_python <- function(text) {
    patterns <- c(
        ws = "^[ \t\f]+",
        cont = "^\\\\\n",
        comment = "^#[^\n]*",
        nl = "^\n",
        str = paste0("^[rRbBuU]?('([^'\\\\\n]|\\\\.)*'|",
                     "\"([^\"\\\\\n]|\\\\.)*\")"),
        num = "^[0-9][0-9_]*(\\.[0-9]*)?([eE][-+]?[0-9]+)?",
        name = "^[A-Za-z_][A-Za-z0-9_]*",
        op = "^[-+*/%=(),:.<>!\\[\\]{}]+")
    tokens <- list()
    pos <- 1L
    n <- nchar(text)
    while (pos <= n) {
        rest <- substr(text, pos, n)
        hit <- FALSE
        for (type in names(patterns)) {
            m <- regexpr(patterns[[type]], rest, perl = TRUE)
            if (m == 1L) {
                len <- attr(m, "match.length")
                if (!type %in% c("ws", "cont", "comment")) {
                    tokens[[length(tokens) + 1L]] <-
                        list(type = type, text = substr(rest, 1L, len))
                }
                pos <- pos + len
                hit <- TRUE
                break
            }
        }
        if (!hit) {
            tokens[[length(tokens) + 1L]] <-
                list(type = "other", text = substr(rest, 1L, 1L))
            pos <- pos + 1L
        }
    }
    tokens
}

## Statements end at a newline outside brackets
split_statements <- function(tokens) {
    out <- list()
    cur <- list()
    depth <- 0L
    for (tok in tokens) {
        if (tok$type == "op") {
            depth <- depth + nchar(gsub("[^([{]", "", tok$text)) -
                nchar(gsub("[^])}]", "", tok$text))
        }
        if (tok$type == "nl") {
            if (depth > 0L) next
            if (length(cur) > 0) out[[length(out) + 1L]] <- cur
            cur <- list()
        } else {
            cur[[length(cur) + 1L]] <- tok
        }
    }
    if (length(cur) > 0) out[[length(out) + 1L]] <- cur
    out
}

## expr := term ('+' term)* ; term := atom atom* (adjacent strings) ;
## atom := STRING | NUMBER | NAME | '(' expr ')'. NULL if not understood.
eval_python_expr <- function(tokens, env) {
    pos <- 1L
    peek <- function() if (pos <= length(tokens)) tokens[[pos]] else NULL
    atom <- function() {
        tok <- peek()
        if (is.null(tok)) return(NULL)
        pos <<- pos + 1L
        switch(tok$type,
               str = list(type = "str", value = python_string(tok$text)),
               num = list(type = "num", value = gsub("_", "", tok$text)),
               name = {
                   if (tok$text %in% c("True", "False", "None")) {
                       list(type = "const", value = tok$text)
                   } else if (!is.null(env[[tok$text]]) &&
                              env[[tok$text]]$type != "unknown") {
                       env[[tok$text]]
                   } else NULL
               },
               op = if (tok$text == "(") {
                   v <- expr()
                   close <- peek()
                   if (is.null(v) || is.null(close) ||
                       close$text != ")") return(NULL)
                   pos <<- pos + 1L
                   v
               } else NULL,
               NULL)
    }
    term <- function() {
        v <- atom()
        while (!is.null(v) && v$type == "str" && !is.null(peek()) &&
               peek()$type == "str") {
            w <- atom()
            v$value <- paste0(v$value, w$value)
        }
        v
    }
    expr <- function() {
        v <- term()
        while (!is.null(v) && !is.null(peek()) && peek()$type == "op" &&
               peek()$text == "+") {
            pos <<- pos + 1L
            w <- term()
            if (is.null(w)) return(NULL)
            v <- python_add(v, w)
        }
        v
    }
    v <- expr()
    if (pos <= length(tokens)) NULL else v
}

python_add <- function(a, b) {
    if (a$type == "str" && b$type == "str") {
        list(type = "str", value = paste0(a$value, b$value))
    } else if (a$type == "num" && b$type == "num") {
        s <- as.numeric(a$value) + as.numeric(b$value)
        int <- !grepl("[.eE]", paste0(a$value, b$value))
        list(type = "num", value = if (int) format(s, scientific = FALSE)
                                   else as.character(s))
    } else {
        NULL
    }
}

## The value of a Python string literal
python_string <- function(text) {
    raw <- grepl("^[rR]", text)
    body <- sub("^[rRbBuU]?", "", text)
    body <- substr(body, 2L, nchar(body) - 1L)
    if (raw) return(body)
    escapes <- c(n = "\n", t = "\t", r = "\r", "\\" = "\\", "'" = "'",
                 "\"" = "\"")
    m <- gregexpr("\\\\.", body)
    regmatches(body, m) <- lapply(regmatches(body, m), function(parts) {
        ch <- substr(parts, 2L, 2L)
        ifelse(ch %in% names(escapes), escapes[ch], parts)
    })
    body
}
