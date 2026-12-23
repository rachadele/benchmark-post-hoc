#!/usr/bin/env Rscript
# Cell type taxonomy figure (Supplementary Figure S2), without the global level.
#
# Copied from sc-manuscript/documents/taxonomy/generate_taxonomy_figure.R
# (git 603ee3f, sha256 d54813fa...) on 2026-12-21 and changed to drop the Global
# column (Neuron, Non-neuron, Neural progenitor) and its connectors. The global
# column is still read, only to keep the row order of the four-level figure.
#
# Draws the three-level hierarchy (family > class > subclass) from the
# human and mouse census maps, with one row per subclass and a presence grid
# showing which species each subclass occurs in.
#
# Run:
#   Rscript benchmark-post-hoc/note02_taxonomy/taxonomy_hierarchy_no_global/generate_taxonomy_figure.R
#
# Inputs : sc-manuscript/documents/taxonomy/census_map_human.tsv
#          sc-manuscript/documents/taxonomy/census_map_mouse_author.tsv (families from
#            annotation-benchmark/meta/census_map_mouse_author.tsv after the
#            cortical/hippocampal glutamatergic split, mapped by class; subclass
#            names kept as shared with human, e.g. L6 CT, L5/6 NP)
# Outputs: <this folder>/taxonomy_hierarchy.png (PNG only, 183 mm, text >= 10 pt)
#          <this folder>/taxonomy_hierarchy.json (input hashes, run metadata)

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(ggplot2)
  library(igraph)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = FALSE)
script_path <- normalizePath(sub("^--file=", "", args[grep("^--file=", args)]))
out_dir <- dirname(script_path)
repo <- normalizePath(file.path(out_dir, "..", "..", "..", "sc-manuscript"))
tax_dir <- file.path(repo, "documents", "taxonomy")
inputs <- c(human = file.path(tax_dir, "census_map_human.tsv"),
            mouse = file.path(tax_dir, "census_map_mouse_author.tsv"))
levels_ <- c("global", "family", "class", "subclass")
draw_levels <- c("family", "class", "subclass")   # global read for row order only

# ---- Read and combine --------------------------------------------------------
read_map <- function(path, sp) {
  read_tsv(path, show_col_types = FALSE) %>%
    select(all_of(levels_)) %>%
    distinct() %>%
    mutate(species = sp)
}
human <- read_map(inputs[["human"]], "human") %>%
  # The human map uses GABAergic/Glutamatergic as global labels; the mouse map
  # and the manuscript put both under Neuron.
  mutate(global = ifelse(global %in% c("GABAergic", "Glutamatergic"),
                         "Neuron", global))
mouse <- read_map(inputs[["mouse"]], "mouse") %>%
  # The pipeline names mouse Macrophage central nervous system macrophage
  # (CL:0000878), a different term from human macrophage (CL:0000235).
  mutate(across(c(subclass, class), ~ ifelse(.x == "Macrophage", "CNS macrophage", .x)))
tax <- bind_rows(human, mouse)

# ---- Resolve cross-species conflicts ------------------------------------------
# A subclass should have the same ancestors in both species. Where the maps
# disagree (e.g. microglia: family "Microglia" in human, "CNS macrophage" in
# mouse), the conflicting names are merged into one node whose label names
# each species' term, and a warning is printed.
node_key <- function(lvl, x) paste(lvl, x, sep = "::")
group_of <- list(); label_of <- list(); conflicts <- list()
for (lvl in c("class", "family", "global")) {
  pairs <- tax %>% distinct(subclass, name = .data[[lvl]], species)
  # names at this level linked by sharing a subclass
  links <- pairs %>% group_by(subclass) %>%
    summarise(names = list(unique(name)), .groups = "drop") %>%
    filter(lengths(names) > 1)
  g <- make_empty_graph(directed = FALSE) +
    vertices(unique(pairs$name))
  for (nm in links$names) g <- g + path(nm)
  comp <- components(g)$membership
  for (cid in unique(comp)) {
    nms <- names(comp)[comp == cid]
    canon <- nms[1]
    if (length(nms) > 1) {
      sp_lab <- vapply(nms, function(n) {
        sp <- sort(unique(pairs$species[pairs$name == n]))
        sprintf("%s (%s)", n, paste(sp, collapse = ", "))
      }, character(1))
      # name the node after the term covering more subclasses
      n_sub <- vapply(nms, function(n) length(unique(pairs$subclass[pairs$name == n])), 1)
      canon <- nms[order(-n_sub, nms)][1]
      ord <- order(nms != canon)
      lab <- paste(sp_lab[ord], collapse = "\n")
      conflicts[[length(conflicts) + 1]] <- list(level = lvl, names = nms,
        subclasses = sort(unique(pairs$subclass[pairs$name %in% nms])))
      warning(sprintf("%s-level conflict between species: %s", lvl,
                      paste(sp_lab, collapse = " vs ")), call. = FALSE)
    } else lab <- canon
    for (n in nms) group_of[[node_key(lvl, n)]] <- canon
    label_of[[node_key(lvl, canon)]] <- lab
  }
  tax[[lvl]] <- vapply(tax[[lvl]], function(n) group_of[[node_key(lvl, n)]], "")
}

# ---- Build tree ---------------------------------------------------------------
# Nodes are identified by their full path so that a name reused at two levels
# (e.g. Oligodendrocyte as family, class and subclass) stays one row.
paths <- tax %>% distinct(global, family, class, subclass)
dup <- paths %>% count(subclass) %>% filter(n > 1)
if (nrow(dup)) stop("Subclass with more than one parent after merging: ",
                    paste(dup$subclass, collapse = ", "))

presence <- tax %>% distinct(subclass, species)

# Order: global and family by first appearance (human first, then mouse);
# within a family, classes and subclasses likewise.
first_pos <- function(x) match(x, unique(x))
paths <- paths %>%
  mutate(o1 = first_pos(global), o2 = first_pos(family),
         o3 = first_pos(class), o4 = first_pos(subclass)) %>%
  arrange(o1, o2, o3, o4) %>%
  mutate(y = -row_number())

nodes <- bind_rows(lapply(seq_along(draw_levels), function(i) {
  lv <- draw_levels[i]
  cols <- draw_levels[seq_len(i)]
  paths %>%
    group_by(across(all_of(cols))) %>%
    summarise(y = (max(y) + min(y)) / 2, n_child = NA_integer_,
              family = first(family), .groups = "drop") %>%
    mutate(level = lv, depth = i,
           name = .data[[lv]],
           id = do.call(paste, c(across(all_of(cols)), sep = " > ")),
           parent = if (i > 1) do.call(paste, c(across(all_of(cols[-i])), sep = " > ")) else NA_character_)
})) %>% select(id, parent, name, level, depth, y, family)

nodes <- nodes %>%
  left_join(nodes %>% count(parent, name = "n_child"), by = c("id" = "parent")) %>%
  mutate(n_child = coalesce(n_child, 0L))
only_child_name <- nodes %>% group_by(parent) %>%
  summarise(child_name = if (n() == 1) first(name) else NA_character_, .groups = "drop")
nodes <- nodes %>%
  left_join(only_child_name, by = c("id" = "parent")) %>%
  mutate(
    label = vapply(seq_along(name), function(k) {
      l <- label_of[[node_key(level[k], name[k])]]
      if (is.null(l)) name[k] else l
    }, ""),
    # Internal nodes with a single, same-named child are left unlabelled.
    show_label = level == "subclass" | is.na(child_name) | child_name != name
  )
# Display-only rename (census label kept in the data)
nodes$label[nodes$label == "Neural stem cell"] <- "Neural progenitor"

# Display-only label fixes for the human immune rows
nodes$label[nodes$label == "B Cell"] <- "B cell"
nodes$label[nodes$label == "T Cell"] <- "T cell"

# ---- Geometry -----------------------------------------------------------------
# x in mm across the 183 mm page (179 mm inside the margins), set so that 10 pt
# labels fit between each parent's connector and the next node without crossing lines
x_of <- c(family = 80, class = 114.5, subclass = 122)   # same x as the four-level figure
nodes$x <- x_of[nodes$level]
elbow <- 3.6
edges <- nodes %>% filter(!is.na(parent)) %>%
  inner_join(nodes %>% select(id, px = x, py = y), by = c("parent" = "id")) %>%
  rename(cx = x, cy = y)
# parent stub, vertical connector, horizontal run into the child
# (stub and connector take the parent's colour, the run the child's)
edges <- edges %>% left_join(nodes %>% select(id, plevel = level), by = c("parent" = "id"))
seg <- bind_rows(
  edges %>% transmute(x = px, xend = px + elbow, y = py, yend = py, family, plevel, z = 1),
  edges %>% transmute(x = px + elbow, xend = px + elbow, y = py, yend = cy, family, plevel, z = 1),
  edges %>% transmute(x = px + elbow, xend = cx, y = cy, yend = cy, family, plevel = "child", z = 2)
) %>% distinct()

leaf <- nodes %>% filter(level == "subclass")
pres_x <- c(human = 160.5, mouse = 172.5)
grid <- tidyr::expand_grid(subclass = leaf$name, species = names(pres_x)) %>%
  left_join(leaf %>% select(subclass = name, y, family), by = "subclass") %>%
  left_join(presence %>% mutate(present = TRUE), by = c("subclass", "species")) %>%
  mutate(present = coalesce(present, FALSE), x = pres_x[species])

# ---- Colours: shared manuscript palette (level "family") ------------------------
# Same colours as Figures 2 and 3; exact family name first, then the palette label
# contained in the (merged) node name, then aliases for names the palette lacks.
source(file.path(repo, "scripts", "paths_config.R"))
palette_tsv <- file.path(path_cfg("WORKSPACE"), "benchmark-post-hoc", "manuscript_palette.tsv")
pal <- read.delim(palette_tsv, comment.char = "")
fam_palette <- setNames(pal$hex[pal$level == "family"], pal$label[pal$level == "family"])
fam_alias <- c(Leukocyte = "Immune")
fam_levels <- unique(paths$family)
fam_col <- sapply(fam_levels, function(f) {
  if (f %in% names(fam_palette)) return(fam_palette[[f]])
  if (f %in% names(fam_alias)) return(fam_palette[[fam_alias[[f]]]])
  hit <- names(fam_palette)[vapply(names(fam_palette), function(k) grepl(k, f, fixed = TRUE), logical(1))]
  if (length(hit) == 0) stop("no colour for family ", f, call. = FALSE)
  fam_palette[[hit[1]]]
})
names(fam_col) <- fam_levels
nodes <- nodes %>% mutate(col = fam_col[family])
seg <- seg %>% mutate(col = fam_col[family]) %>% arrange(z)

# ---- Internal labels: each on its own branch -----------------------------------
pt <- 10                        # label size in points (lab minimum at print size)
pt_head <- 12                   # column headers act as axis titles
fs <- pt / .pt
n_leaf <- nrow(leaf)
line_rows <- 0.75               # one 10 pt line at lineheight 0.9, in rows
# Line breaks so each label fits between its parent's connector and its node
wrap_lab <- c("Cortical glutamatergic\n(mouse) /\nGlutamatergic (human)" =
                "Cortical glutamatergic (mouse)\nGlutamatergic (human)",
              "CNS macrophage\n(mouse) /\nMicroglia (human)" =
                "CNS macrophage (mouse)\nMicroglia (human)",
              "Hippocampal\nglutamatergic" = "Hippocampal glutamatergic",
              "Hippocampal\nneuron" = "Hippocampal neuron",
              "deep layer\nnon-IT" = "deep layer non-IT")
inner <- nodes %>% filter(show_label, level %in% c("family", "class")) %>%
  mutate(label = ifelse(label %in% wrap_lab, names(wrap_lab)[match(label, wrap_lab)], label),
         n_line = lengths(strsplit(label, "\n")),
         need = n_line * line_rows + 0.3)
# Labels sit right-aligned to the node, above the incoming branch when the rows up
# to the next branch at the same level leave room, otherwise below it.
inner$above <- NA
for (k in seq_len(nrow(inner))) {
  ys <- nodes$y[nodes$level == inner$level[k]]
  up <- min(c(ys[ys > inner$y[k]], 0.45), na.rm = TRUE) - inner$y[k]
  dn <- inner$y[k] - max(c(ys[ys < inner$y[k]], -n_leaf - 0.6))
  inner$above[k] <- if (up >= inner$need[k]) TRUE else if (dn >= inner$need[k]) FALSE else
    stop("no room for label ", inner$label[k], call. = FALSE)
}
# Width check: the widest line must end before the parent's connector
lab_w <- vapply(strsplit(inner$label, "\n"), function(l)
  max(systemfonts::string_width(l, family = "sans", size = pt, res = 72, bold = TRUE)) * 25.4 / 72, 1)
# family nodes are now roots: their labels may run to the left page edge
left_bound <- ifelse(inner$level == "class", x_of[["family"]] + elbow + 0.8, 0)
room <- inner$x - 1.2 - left_bound
if (any(lab_w > room)) stop("label wider than its branch: ",
                            paste(inner$label[lab_w > room], collapse = ", "), call. = FALSE)

# ---- Plot ---------------------------------------------------------------------

top <- 3.6                      # room above the rule for the rotated species headers
rule_y <- 0.45
headers <- tibble(
  x = c(x_of, pres_x),
  lab = c("Family", "Class", "Subclass", "Human", "Mouse"),
  hj = c(0.5, 1, 0, 0, 0)   # Class right-aligned to its node so it clears Subclass
)

p <- ggplot() +
  geom_segment(data = seg, aes(x, y, xend = xend, yend = yend, colour = col),
               linewidth = 0.35, lineend = "square") +
  geom_point(data = nodes, aes(x, y, fill = col),
             shape = 21, colour = "white", stroke = 0.3,
             size = ifelse(nodes$level == "subclass", 1.8, 2.6)) +
  # internal labels on their own branch, right-aligned to the node
  geom_text(data = inner,
            aes(x - 1.2, y + ifelse(above, 0.12, -0.12), label = label, colour = col,
                vjust = ifelse(above, 0, 1)),
            hjust = 1, size = fs, lineheight = 0.9, fontface = "bold") +
  geom_text(data = leaf, aes(x + 1.8, y, label = label),
            hjust = 0, size = fs, colour = "#1A1A1A") +
  # presence grid
  geom_tile(data = grid, aes(x, y), width = 11, height = 0.86,
            fill = "#F2F2F2", colour = NA) +
  geom_point(data = filter(grid, present), aes(x, y, fill = fam_col[family]),
             shape = 22, size = 2.6, colour = "white", stroke = 0.2) +
  geom_text(data = filter(headers, !lab %in% c("Human", "Mouse")),
            aes(x + ifelse(lab == "Class", 2, 0), rule_y + 0.65, label = lab, hjust = hj),
            size = pt_head / .pt, fontface = "bold", colour = "#1A1A1A") +
  # species headers run upwards over their 11 mm columns
  geom_text(data = filter(headers, lab %in% c("Human", "Mouse")),
            aes(x, rule_y + 0.35, label = lab), angle = 90, hjust = 0, vjust = 0.5,
            size = pt / .pt, fontface = "bold", colour = "#1A1A1A") +
  annotate("segment", x = 0, xend = 179,
           y = rule_y, yend = rule_y, linewidth = 0.25, colour = "#999999") +
  scale_colour_identity() +
  scale_fill_identity() +
  scale_x_continuous(limits = c(0, 179), expand = c(0, 0)) +
  scale_y_continuous(limits = c(-n_leaf - 0.6, top), expand = c(0, 0)) +
  theme_void() +
  theme(plot.background = element_rect(fill = "white", colour = NA),
        plot.margin = margin(2, 2, 2, 2, "mm"))

width_mm <- 183
height_mm <- 5.4 * (n_leaf + 0.6 + top)
base <- file.path(out_dir, "taxonomy_hierarchy")
ggsave(paste0(base, ".png"), p, width = width_mm, height = height_mm,
       units = "mm", dpi = 600, device = ragg::agg_png, bg = "white")

# ---- Provenance sidecar --------------------------------------------------------
sha256 <- function(f) sub(" .*", "", system2("shasum", c("-a", "256", shQuote(f)), stdout = TRUE))
git_head <- tryCatch(system2("git", c("-C", shQuote(repo), "rev-parse", "HEAD"), stdout = TRUE),
                     error = function(e) NA)
meta <- list(
  figure = "taxonomy_hierarchy",
  generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
  script = script_path,
  script_sha256 = sha256(script_path),
  sc_manuscript_git_head = git_head,
  change = "Global level (Neuron, Non-neuron, Neural progenitor) removed; rows, x positions, colours and labels otherwise as the 2026-12-14 four-level figure",
  data_version = "census maps annotation-benchmark 11904b5 meta/; subclass labels match sc-annotation-pipeline-rachel-dev subclassmerged-default f1ef076 rename tables",
  palette = list(path = palette_tsv, sha256 = sha256(palette_tsv)),
  inputs = lapply(inputs, function(f) list(path = sub(paste0(repo, "/"), "", f),
                                           sha256 = sha256(f),
                                           mtime = format(file.mtime(f), "%Y-%m-%dT%H:%M:%S%z"))),
  counts = list(subclasses = n_leaf,
                human_only = sum(!leaf$name %in% presence$subclass[presence$species == "mouse"]),
                mouse_only = sum(!leaf$name %in% presence$subclass[presence$species == "human"])),
  cross_species_conflicts = conflicts,
  size_mm = c(width_mm, height_mm)
)
write_json(meta, paste0(base, ".json"), auto_unbox = TRUE, pretty = TRUE)
cat(sprintf("Wrote %s.{png,json}: %d subclasses (%d human only, %d mouse only)\n",
            base, n_leaf, meta$counts$human_only, meta$counts$mouse_only))
