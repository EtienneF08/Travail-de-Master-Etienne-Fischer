# =====================================================================
# Versions « publication » des deux tableaux descriptifs
# Données : reprises telles quelles de script/tableau_descriptif.R (tab1, tab2, titres, notes)
#           -> seule la mise en page change ; les originaux ne sont pas réécrits
# Style   : titre et notes hors du tableau, trois lignes (booktabs), « – » pour NR,
#           demi-cadratin dans les périodes, Arial 8 pt, A4 paysage
# Sorties : tableaux/Tableau_descriptif_publication.docx, tableaux/Tableau_annexe_publication.docx
# =====================================================================

# Données calculées par le script principal ; ses .docx vont dans un dossier temporaire
Sys.setenv(TAB_OUT = tempdir())
invisible(capture.output(suppressMessages(source("script/tableau_descriptif.R"))))
Sys.unsetenv("TAB_OUT")

POLICE <- "Arial"
TAILLE <- 8
trait  <- fp_border(width = 1)      # lignes principales (haut, sous l'en-tête, bas)
fin    <- fp_border(width = 0.5)    # traits fins (Total, « Not included »)

# Mise en forme des cellules uniquement : NR -> « – », tiret -> demi-cadratin dans les périodes
publier <- function(df) {
  df[] <- lapply(df, function(x) { x[x == "NR"] <- "–"; gsub("\\bNR\\b", "–", x) })
  if ("periode" %in% names(df)) df$periode <- sub("^(\\d{4})-(\\d{4})$", "\\1–\\2", df$periode)
  df
}

tableau_pub <- function(df, haut, bas, largeurs) {
  i_tot <- which(startsWith(df$etude, "Total"))
  i_sep <- i_tot + 1
  ft <- flextable(df)
  ft <- set_header_labels(ft, values = setNames(as.list(bas), names(df)))
  # Tous les noms de colonnes sur la ligne du haut (même ligne de base, sans fusion verticale) ;
  # la ligne du bas ne porte que les sous-en-têtes (LT / LR, unités)
  ft <- add_header_row(ft, values = haut$valeurs, colwidths = haut$largeurs)
  ft <- merge_at(ft, i = i_sep, j = seq_along(df), part = "body")
  ft <- border_remove(ft)
  ft <- bg(ft, bg = "white", part = "all")
  ft <- font(ft, fontname = POLICE, part = "all")
  ft <- fontsize(ft, size = TAILLE, part = "all")
  ft <- bold(ft, part = "header")
  ft <- italic(ft, i = c(i_tot, i_sep), part = "body")
  ft <- align(ft, align = "center", part = "all")
  ft <- align(ft, j = 1, align = "left", part = "all")
  ft <- align(ft, i = i_sep, align = "left", part = "body")
  ft <- valign(ft, valign = "center", part = "all")
  ft <- valign(ft, valign = "bottom", part = "header")
  # Trois lignes + traits fins au-dessus du Total et de « Not included »
  ft <- hline_top(ft, border = trait, part = "header")
  ft <- hline_bottom(ft, border = trait, part = "header")
  ft <- hline_bottom(ft, border = trait, part = "body")
  ft <- hline(ft, i = i_tot - 1, border = fin, part = "body")
  ft <- hline(ft, i = i_sep - 1, border = fin, part = "body")
  ft <- width(ft, width = largeurs)
  ft <- set_table_properties(ft, layout = "fixed")
  ft <- padding(ft, padding.top = 1.5, padding.bottom = 1.5, padding.left = 2, padding.right = 2, part = "all")
  ft
}

ecrire <- function(ft, titre, notes, fichier) {
  num  <- sub("^((Supplementary )?Table( \\d+)?\\.).*$", "\\1", titre)
  rest <- substring(titre, nchar(num) + 1)
  p_tit  <- fp_text(font.family = POLICE, font.size = 10)
  p_note <- fp_text(font.family = POLICE, font.size = 8)
  doc <- read_docx()
  doc <- body_add_fpar(doc, fpar(ftext(num, update(p_tit, bold = TRUE)), ftext(rest, p_tit),
                                 fp_p = fp_par(padding.bottom = 4)))
  doc <- body_add_flextable(doc, ft, align = "left")
  for (n in notes) doc <- body_add_fpar(doc, fpar(ftext(n, p_note), fp_p = fp_par(padding.top = 1.5)))
  doc <- body_set_default_section(doc, prop_section(
    page_size = page_size(orient = "landscape", width = 8.27, height = 11.69),
    page_margins = page_mar(top = 0.5, bottom = 0.5, left = 0.45, right = 0.45)))
  print(doc, target = fichier)
}

# ---------------------------------------------------------------------
# Table 1 (A4 paysage : 19 colonnes, illisible en portrait)
# ---------------------------------------------------------------------
t1 <- publier(tab1)
t1$nos[t1$nos == "ROBUST-RCT: probably low"] <- "Probably lowᵈ"
# Légende minimale (méthodes décrites dans l'article)
notes1 <- c(
  "ᵃ Median (other values: mean). ᵇ Inclusion criterion (node-negative patients only); excluded from the weighted mean. ᵈ ROBUST-RCT (other studies: Newcastle–Ottawa Scale, maximum 9). –, not reported.",
  "AT, as-treated; ITT, intention-to-treat; LR, liver resection; LT, liver transplantation; MC, multicentre; R, retrospective; RCT, randomized controlled trial; SC, single-centre.")

ft_pub1 <- tableau_pub(
  t1,
  haut = list(valeurs = c("Study", "Region", "Period", "Design", "Population", "Neoadjuvant (LT)",
                          "Risk of bias", "n (ITT / AT)", "Age, years", "Male, %", "N+, %", "R0, %",
                          "Vascular resection", "Dropout LT, %"),
              largeurs = c(rep(1, 7), rep(2, 5), 1, 1)),
  bas = c(rep("", 7), rep(c("LT", "LR"), 5), "LR, n (%)", ""),
  largeurs = c(1.22, 0.82, 0.7, 0.8, 0.7, 0.78, 0.7, rep(0.6, 2), rep(0.33, 8), 0.66, 0.55))
ecrire(ft_pub1, ft1$header$dataset[1, 1], notes1, "tableaux/Tableau_descriptif_publication.docx")

# ---------------------------------------------------------------------
# Tableau supplémentaire (A4 paysage, 20 colonnes de valeurs)
# ---------------------------------------------------------------------
t2 <- publier(tab2)
# Légende minimale (méthodes décrites dans l'article)
notes2 <- c(
  "ᶜ Intention-to-treat overall survival. –, not reported.",
  "AT, as-treated; LR, liver resection; LT, liver transplantation; OS, overall survival; RFS, recurrence-free survival.")

ft_pub2 <- tableau_pub(
  t2,
  haut = list(valeurs = c("Study", "n (AT)", "Tumour size, mm",
                          "1-year OS, %", "3-year OS, %", "5-year OS, %",
                          "1-year RFS, %", "3-year RFS, %", "5-year RFS, %",
                          "Major morbidity, %", "30-day mortality, %"),
              largeurs = c(1, rep(2, 10))),
  bas = c("", rep(c("LT", "LR"), 10)),
  largeurs = c(1.95, rep(0.4, 4), rep(0.39, 12), rep(0.5, 4)))
ecrire(ft_pub2, ft2$header$dataset[1, 1], notes2, "tableaux/Tableau_annexe_publication.docx")

cat("Écrit : tableaux/Tableau_descriptif_publication.docx, tableaux/Tableau_annexe_publication.docx\n")
