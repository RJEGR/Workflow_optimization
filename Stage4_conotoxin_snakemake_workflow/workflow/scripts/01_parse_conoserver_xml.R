# =============================================================================
# 01_parse_conoserver_xml.R
# Stage 1.2 - parse ConoServer XML into a tidy TSV (no filtering, no recoding)
#
# Snakemake API (>= 9.0):
#   snakemake@input[["xml_gz"]]
#   snakemake@output[["raw_tsv"]]
#   snakemake@output[["manifest"]]
#   snakemake@log[[1]]
#   snakemake@threads
#
# Hard rules:
#   * Parse as XML (NOT html). ConoServer is real XML with camelCase tags;
#     using read_html() would lowercase them all (a footgun).
#   * Use xml_find_first on each <entry> node to preserve row alignment.
#   * No semantic mutation of values: this script only lifts XML into a flat
#     tidy table. Filtering and dedup live in scripts 02_ and 03_.
#
# WHY THE DOCTYPE INJECTION (bug fix 2026-06-26)
# ----------------------------------------------
# The ConoServer XML embeds HTML entity references (&alpha;, &mu;, &ouml;,
# ...) in author / title fields. Strict XML does not predefine them, so a
# bare read_xml() fails with:
#     Entity 'alpha' not defined
# The legacy R script worked around this with read_xml(..., as_html = TRUE),
# which has the unwanted side effect of lowercasing all element names
# (e.g. organismLatin -> organismlatin). Here we instead synthesise a
# DOCTYPE block that declares every entity ConoServer uses, prepend it to
# the document, and parse with strict XML. CamelCase tags survive and the
# entity references resolve to their UTF-8 equivalents.
# =============================================================================

suppressPackageStartupMessages({
  library(xml2)
  library(readr)
  library(dplyr)
  library(jsonlite)
})

options(stringsAsFactors = FALSE, readr.show_col_types = FALSE)

# -- I/O wiring ---------------------------------------------------------------
xml_gz_path   <- snakemake@input[["xml_gz"]]
raw_tsv_path  <- snakemake@output[["raw_tsv"]]
manifest_path <- snakemake@output[["manifest"]]
log_path      <- snakemake@log[[1]]

dir.create(dirname(raw_tsv_path),  recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(log_path),      recursive = TRUE, showWarnings = FALSE)

log_con <- file(log_path, open = "wt")
sink(log_con, type = "message")
on.exit({ sink(type = "message"); close(log_con) }, add = TRUE)

message("[", format(Sys.time(), "%FT%T%z"), "] Reading ", xml_gz_path)

# -----------------------------------------------------------------------------
# Entity table.  Lower- and upper-case Greek letters used in conotoxin
# nomenclature plus accented Latin letters from author names. Add new ones
# here if a future ConoServer snapshot introduces them (the parser will
# fail loudly with 'Entity X not defined' so the missing one is obvious).
# -----------------------------------------------------------------------------
.html_entities <- c(
  "alpha", "beta", "gamma", "delta", "epsilon", "zeta", "eta", "theta",
  "iota", "kappa", "lambda", "mu", "nu", "xi", "omicron", "pi", "rho",
  "sigma", "tau", "upsilon", "phi", "chi", "psi", "omega",
  "Alpha", "Beta", "Gamma", "Delta", "Epsilon", "Zeta", "Eta", "Theta",
  "Iota", "Kappa", "Lambda", "Mu", "Nu", "Xi", "Omicron", "Pi", "Rho",
  "Sigma", "Tau", "Upsilon", "Phi", "Chi", "Psi", "Omega",
  "aacute", "eacute", "iacute", "oacute", "uacute",
  "auml",   "euml",   "iuml",   "ouml",   "uuml",
  "agrave", "egrave", "igrave", "ograve", "ugrave",
  "ntilde", "ccedil", "micro"
)

# Map every name to its UTF-8 replacement using htmltools / utils if present;
# fall back to a hand-built lookup so the script has no hidden dependency.
.entity_table <- c(
  alpha = "α", beta = "β", gamma = "γ", delta = "δ",
  epsilon = "ε", zeta = "ζ", eta = "η", theta = "θ",
  iota = "ι", kappa = "κ", lambda = "λ", mu = "μ",
  nu = "ν", xi = "ξ", omicron = "ο", pi = "π",
  rho = "ρ", sigma = "σ", tau = "τ", upsilon = "υ",
  phi = "φ", chi = "χ", psi = "ψ", omega = "ω",
  Alpha = "Α", Beta = "Β", Gamma = "Γ", Delta = "Δ",
  Epsilon = "Ε", Zeta = "Ζ", Eta = "Η", Theta = "Θ",
  Iota = "Ι", Kappa = "Κ", Lambda = "Λ", Mu = "Μ",
  Nu = "Ν", Xi = "Ξ", Omicron = "Ο", Pi = "Π",
  Rho = "Ρ", Sigma = "Σ", Tau = "Τ", Upsilon = "Υ",
  Phi = "Φ", Chi = "Χ", Psi = "Ψ", Omega = "Ω",
  aacute = "á", eacute = "é", iacute = "í",
  oacute = "ó", uacute = "ú",
  auml   = "ä", euml   = "ë", iuml   = "ï",
  ouml   = "ö", uuml   = "ü",
  agrave = "à", egrave = "è", igrave = "ì",
  ograve = "ò", ugrave = "ù",
  ntilde = "ñ", ccedil = "ç", micro  = "µ"
)

.build_doctype <- function() {
  decls <- paste0(
    "  <!ENTITY ", names(.entity_table),
    ' "', unname(.entity_table), '">'
  )
  paste0("<!DOCTYPE conoserver [\n",
         paste(decls, collapse = "\n"),
         "\n]>\n")
}

# -- Read raw bytes from the (possibly gzipped) file -------------------------
.read_xml_bytes <- function(path) {
  if (grepl("\\.gz$", path)) {
    con <- gzfile(path, open = "rb")
    on.exit(close(con), add = TRUE)
  } else {
    con <- file(path, open = "rb")
    on.exit(close(con), add = TRUE)
  }
  raw <- readBin(con, what = "raw", n = file.info(path)$size * 20L)
  # Decode as UTF-8 text. ConoServer files are UTF-8 in practice.
  rawToChar(raw)
}

xml_text_raw <- .read_xml_bytes(xml_gz_path)
doctype <- .build_doctype()

# Splice the DOCTYPE in right after the <?xml ... ?> declaration if present,
# otherwise prepend it. This keeps the prologue order required by XML 1.0.
if (grepl("^\\s*<\\?xml[^?]*\\?>", xml_text_raw)) {
  xml_text_fixed <- sub(
    "(\\?>)",
    paste0("\\1\n", doctype),
    xml_text_raw
  )
} else {
  xml_text_fixed <- paste0(doctype, xml_text_raw)
}

doc <- read_xml(xml_text_fixed)

entries <- xml_find_all(doc, ".//entry")
message("Entries found: ", length(entries))

# -- One node -> one tidy row -------------------------------------------------
extract_entry <- function(node) {
  txt <- function(xp) {
    n <- xml_find_first(node, xp)
    if (inherits(n, "xml_missing")) NA_character_ else xml_text(n)
  }
  # name@feature attribute is preserved for auditability, but is NOT used
  # by 02_filter_records.R: ConoServer sets feature="patent" on every
  # entry, so it cannot discriminate. The text-based filter is in 02_.
  name_node    <- xml_find_first(node, "./name")
  name_feature <- if (inherits(name_node, "xml_missing")) NA_character_
                  else xml_attr(name_node, "feature")

  # First protein sub-record only (matches legacy behaviour)
  prot <- xml_find_first(node, "./proteinsEncoded/protein")
  prot_field <- function(xp) {
    if (inherits(prot, "xml_missing")) NA_character_
    else {
      n <- xml_find_first(prot, xp)
      if (inherits(n, "xml_missing")) NA_character_ else xml_text(n)
    }
  }

  tibble(
    entry_id        = txt("./id"),
    name            = txt("./name"),
    name_feature    = name_feature,
    organismLatin   = txt("./organismLatin"),
    organismDiet    = txt("./organismDiet"),
    organismRegion  = txt("./organismRegion"),
    sequence        = toupper(txt("./sequence")),
    proteinId       = prot_field("./proteinId"),
    proteinName     = prot_field("./proteinName"),
    geneSuperfamily = prot_field("./geneSuperfamily"),
    proteinSequence = prot_field("./proteinSequence")
  )
}

raw <- bind_rows(lapply(entries, extract_entry))
message("Tidy rows: ", nrow(raw))

# -- Write outputs ------------------------------------------------------------
write_tsv(raw, raw_tsv_path, na = "")

manifest <- list(
  source_xml          = xml_gz_path,
  n_entries           = nrow(raw),
  parsed_at_utc       = format(Sys.time(), "%FT%TZ", tz = "UTC"),
  r_version           = R.version.string,
  xml2_version        = as.character(packageVersion("xml2")),
  parser_options      = "strict XML + synthetic DOCTYPE entity declarations",
  entity_table_size   = length(.entity_table)
)
write_json(manifest, manifest_path, pretty = TRUE, auto_unbox = TRUE)

message("Wrote ", raw_tsv_path, " and ", manifest_path)
