# =====================================================================
# Tableau descriptif des études (LT vs LR, pCCA) + tableau annexe
# Sources : data/CodeBook.1.def..xlsx (feuille Extraction, "NR" = NA)
#           results/survie_1_3_5_ans.csv (survies OS AT retenues : S12/S36/S60)
# Études  : analyse principale = 9 études (8 de la KM combinée OS AT + Vibert 2024, OS ITT)
#           Croome 2015 (sensibilité, à la place de Dong) et Poletto 2026
#           (sous-groupe résection vasculaire) affichés à part, hors total
#           Rea 2005 (cohorte chevauchante) : absent du CodeBook, exclu
# NOS    : scores finaux de NOS_phCCA.docx ; Vibert (essai randomisé) : ROBUST-RCT
# Sorties : tableaux/Tableau_descriptif.docx, tableaux/Tableau_annexe.docx
#           (dossier modifiable par la variable d'environnement TAB_OUT, pour un aperçu)
# =====================================================================

library(readxl)
library(flextable)
library(officer)

# ---------------------------------------------------------------------
# Lecture du CodeBook (ligne 1 = noms, ligne 2 = "YES/NO" à ignorer)
# ---------------------------------------------------------------------
cb <- as.data.frame(suppressMessages(read_excel("data/CodeBook.1.def..xlsx", "Extraction",
                                                na = c("NR", "NA", "/", ""), col_types = "text")))
cb <- cb[!is.na(cb$Study) & cb$Study != "YES", ]

nom_cb <- c(Pichlmayr = "R.Pichlmayr", Iwatsuki = "S.Iwatsuki", Hidalgo = "E.Hidalgo",
            Robles = "R.Robles", Ethun = "Ethnun CG.", Breuer = "E.Breuer", Dong = "Y.Dong",
            Giuseppucci = "A.Giuseppuci", Croome = "P.Croome", Poletto = "E.Poletto")
cb <- cb[match(nom_cb, cb$Study), ]
cb$etude <- names(nom_cb)

num <- function(x) as.numeric(sub(",", ".", x))
prop <- function(x) { x <- num(x); ifelse(!is.na(x) & x > 1, x / 100, x) }  # 30.4 -> 0.304

annee <- as.integer(cb$year)
annee[cb$etude == "Poletto"] <- 2026L      # CodeBook : 2025 ; 2026 comme dans les autres scripts

principales <- c("Pichlmayr", "Iwatsuki", "Hidalgo", "Robles", "Ethun", "Breuer", "Vibert", "Dong", "Giuseppucci")
hors_total  <- c(Croome = "sensitivity analysis only, replaces Dong",
                 Poletto = "vascular resection subgroup only")

# R2 rapporté en commentaire du CodeBook (R0 = 1 - R1 - R2)
r2_LR <- c(Pichlmayr = 0.04)

# Âges rapportés en médiane (vérifié dans les articles, publications/*.pdf) :
#   Ethun Table 1 median (IQR) ; Breuer LT « median recipient age of 51 » ;
#   Dong Table 1 median (IQR) ; Poletto Table 1 median (IQR).
#   Moyennes : Hidalgo (± SD), Robles (SD), Croome (mean ± SD). Giuseppucci : ambigu, laissé sans marque.
age_mediane <- list(LT = c("Ethun", "Breuer", "Dong", "Poletto"),
                    LR = c("Ethun", "Dong", "Poletto"))

# N+ exclu par les critères d'inclusion (Breuer, Table 1 : « No distant or lymph node
# metastases (based on final pathology) ») : affiché 0ᵇ, exclu de la moyenne pondérée
nplus_critere <- "Breuer"

s <- data.frame(
  etude   = cb$etude,
  annee   = annee,
  region  = cb$region,
  periode = cb$period,
  design  = ifelse(grepl("multi", cb$design, ignore.case = TRUE),
                   ifelse(grepl("benchmark", cb$design), "R, MC (benchmark)", "R, MC"),
                   ifelse(grepl("single", cb$design, ignore.case = TRUE), "R, SC", "R")),
  pop     = c("As-treated" = "AT", "As-treated and ITT" = "AT + ITT")[cb$survival_analysis],
  neoadj  = c("Mayo-Protocol" = "Mayo protocol", "Mayo-Like" = "Mayo-like",
              "RT +/- 5-FU" = "RT ± 5-FU", "None" = "None", "NACR" = "NACR")[cb$neoadjuvant_protocol_LT],
  nos     = NA_character_,                 # rempli plus bas (NOS_phCCA.docx)
  nITT_LT = num(cb$n_LT_ITT),  nAT_LT = num(cb$n_transplated),
  nITT_LR = num(cb$n_LR_ITT),  nAT_LR = num(cb$n_resected),
  age_LT  = num(cb$age_mean_LT),        age_LR  = num(cb$age_mean_LR),
  male_LT = prop(cb$male_percent_LT),   male_LR = prop(cb$male_percent_LR),
  nplus_LT = prop(cb$node_status_LT),   nplus_LR = prop(cb$node_status_LR),
  r0_LT   = 1 - prop(cb$resection_status_LT_R1),
  r0_LR   = 1 - prop(cb$resection_status_LR_R1),
  vr_LR   = num(cb$vascular_resection_LR),
  drop_LT = prop(cb$Dropout_rate),
  # annexe
  taille_LT = num(cb$tumor_size_mm_LT),        taille_LR = num(cb$tumor_size_mm_LR),
  morb_LT   = prop(cb$morbidity_major_perc_LT), morb_LR  = prop(cb$morbidity_major_perc_LR),
  mort_LT   = prop(cb$mortality_30d_perc_LT),   mort_LR  = prop(cb$mortality_30d_perc_LR),
  rfs1_LT = prop(cb$rfs_1yr_perc_LT_AT), rfs1_LR = prop(cb$rfs_1yr_perc_LR_AT),
  rfs3_LT = prop(cb$rfs_3yr_perc_LT_AT), rfs3_LR = prop(cb$rfs_3yr_perc_LR_AT),
  rfs5_LT = prop(cb$rfs_5yr_perc_LT_AT), rfs5_LR = prop(cb$rfs_5yr_perc_LR_AT),
  stringsAsFactors = FALSE)
s$agemed_LT <- s$etude %in% age_mediane$LT
s$agemed_LR <- s$etude %in% age_mediane$LR
s$nplus_crit <- s$etude %in% nplus_critere
s$nplus_LT[s$nplus_crit] <- NA          # hors moyenne pondérée
s$nplus_LR[s$nplus_crit] <- NA
s$r0_LR[s$etude %in% names(r2_LR)] <- s$r0_LR[s$etude %in% names(r2_LR)] - r2_LR[s$etude[s$etude %in% names(r2_LR)]]
# Scores NOS finaux (NOS_phCCA.docx, « Overall Score » sur 9)
nos_final <- c(Pichlmayr = 8, Iwatsuki = 6, Hidalgo = 6, Robles = 7, Ethun = 7, Breuer = 8,
               Dong = 8, Giuseppucci = 3, Croome = 7, Poletto = 6)
s$nos <- sprintf("%d/9", nos_final[s$etude])
s[c("region", "periode", "pop", "neoadj")] <- lapply(s[c("region", "periode", "pop", "neoadj")], unname)

# Survies OS AT (valeurs retenues du CSV ; Dong LR = LR total avec et sans VR)
sv <- read.csv("results/survie_1_3_5_ans.csv")
sv <- subset(sv, critere == "OS" & analyse == "AT" & bras %in% c("LT", "LR", "LR (total)"))
sv$bras <- sub(" \\(total\\)", "", sv$bras)
for (t in c(12, 36, 60)) for (b in c("LT", "LR")) {
  x <- subset(sv, bras == b)
  s[[sprintf("os%d_%s", t / 12, b)]] <- x[[paste0("S", t)]][match(s$etude, x$etude)]
}

s$os_itt <- FALSE

# Vibert (TRANSPHIL, essai randomisé, World Consensus Meeting Milan 2024) : absent du CodeBook.
# Seule source : diapositive OS ITT (data/Vibert/Capture d’écran 2026-11-16 à 19.09.39.png) :
# 20 patients randomisés par bras ; OS ITT de results/survie_1_3_5_ans_Vibert.csv.
# Région Europe (essai français) : non indiquée sur la diapositive.
sv_v <- read.csv("results/survie_1_3_5_ans_Vibert.csv")
vib <- s[1, ]; vib[] <- NA
vib$etude <- "Vibert"; vib$annee <- 2024L; vib$region <- "Europe"; vib$design <- "RCT, MC"
vib$pop <- "ITT"; vib$nITT_LT <- 20; vib$nITT_LR <- 20
vib$nos <- "ROBUST-RCT: probably low"   # période d'inclusion absente des diapositives : NR
vib[c("agemed_LT", "agemed_LR", "nplus_crit")] <- FALSE
vib$os_itt <- TRUE
for (t in c(12, 36, 60)) for (b in c("LT", "LR"))
  vib[[sprintf("os%d_%s", t / 12, b)]] <- sv_v[[paste0("S", t)]][sv_v$bras == b]
s <- rbind(s, vib)

# Poids du dropout : n ITT LT ; si absent, n ITT déduit de n AT et du taux (Breuer)
s$w_drop <- ifelse(is.na(s$nITT_LT), s$nAT_LT / (1 - s$drop_LT), s$nITT_LT)

s <- s[order(s$annee, s$etude), ]
pr <- s[s$etude %in% principales, ]
ht <- s[s$etude %in% names(hors_total), ]
stopifnot(nrow(pr) == length(principales), nrow(ht) == length(hors_total))

# ---------------------------------------------------------------------
# Mise en forme
# ---------------------------------------------------------------------
NR  <- "NR"
f1  <- function(x) ifelse(is.na(x), NR, sprintf("%.0f", x))
fp  <- function(x) ifelse(is.na(x), NR, sprintf("%.0f", 100 * x))
fn  <- function(x) ifelse(is.na(x), NR, sprintf("%d", as.integer(round(x))))
fvr <- function(n, tot) ifelse(is.na(n), NR, sprintf("%d (%.0f)", as.integer(n), 100 * n / tot))

# Moyenne pondérée par w sur les études qui rapportent x ; renvoie valeur + k
wmean <- function(x, w) { ok <- !is.na(x) & !is.na(w); c(v = sum(x[ok] * w[ok]) / sum(w[ok]), k = sum(ok)) }
tot_cell <- function(x, w, fmt) { r <- wmean(x, w); if (r["k"] == 0) NR else fmt(unname(r["v"])) }
tot_sum  <- function(x) { ok <- !is.na(x); if (!any(ok)) NR else as.character(sum(x[ok])) }
# Âge avec ᵃ si médiane ; N+ = 0ᵇ si exclu par les critères d'inclusion ; ᶜ = OS ITT (Vibert)
f_age   <- function(x, med) ifelse(is.na(x), NR, paste0(sprintf("%.0f", x), ifelse(med, "ᵃ", "")))
f_nplus <- function(x, crit) ifelse(crit, "0ᵇ", fp(x))
f_os    <- function(x, itt) ifelse(is.na(x), NR, paste0(fp(x), ifelse(itt, "ᶜ", "")))

etiquette <- function(d) sprintf("%s %d", d$etude, d$annee)

lignes_principal <- function(d) data.frame(
  etude = etiquette(d), region = d$region %||% NR, periode = d$periode %||% NR, design = d$design,
  pop = d$pop, neoadj = ifelse(is.na(d$neoadj), NR, d$neoadj), nos = ifelse(is.na(d$nos), NR, d$nos),
  n_LT = paste(fn(d$nITT_LT), "/", fn(d$nAT_LT)), n_LR = paste(fn(d$nITT_LR), "/", fn(d$nAT_LR)),
  age_LT = f_age(d$age_LT, d$agemed_LT), age_LR = f_age(d$age_LR, d$agemed_LR),
  male_LT = fp(d$male_LT), male_LR = fp(d$male_LR),
  nplus_LT = f_nplus(d$nplus_LT, d$nplus_crit), nplus_LR = f_nplus(d$nplus_LR, d$nplus_crit),
  r0_LT = fp(d$r0_LT), r0_LR = fp(d$r0_LR),
  vr_LR = fvr(d$vr_LR, d$nAT_LR), drop_LT = fp(d$drop_LT),
  stringsAsFactors = FALSE)
`%||%` <- function(a, b) ifelse(is.na(a), b, a)

total_principal <- with(pr, data.frame(
  etude = "Total / weighted mean", region = "", periode = "", design = "", pop = "", neoadj = "", nos = "",
  n_LT = paste(tot_sum(nITT_LT), "/", tot_sum(nAT_LT)), n_LR = paste(tot_sum(nITT_LR), "/", tot_sum(nAT_LR)),
  age_LT = tot_cell(age_LT, nAT_LT, f1), age_LR = tot_cell(age_LR, nAT_LR, f1),
  male_LT = tot_cell(male_LT, nAT_LT, fp), male_LR = tot_cell(male_LR, nAT_LR, fp),
  nplus_LT = tot_cell(nplus_LT, nAT_LT, fp), nplus_LR = tot_cell(nplus_LR, nAT_LR, fp),
  r0_LT = tot_cell(r0_LT, nAT_LT, fp), r0_LR = tot_cell(r0_LR, nAT_LR, fp),
  vr_LR = { ok <- !is.na(vr_LR); sprintf("%d (%.0f)", sum(vr_LR[ok]), 100 * sum(vr_LR[ok]) / sum(nAT_LR[ok])) },
  drop_LT = tot_cell(drop_LT, w_drop, fp),
  stringsAsFactors = FALSE))

lignes_annexe <- function(d) data.frame(
  etude = etiquette(d), n_LT = fn(d$nAT_LT), n_LR = fn(d$nAT_LR),
  taille_LT = f1(d$taille_LT), taille_LR = f1(d$taille_LR),
  os1_LT = f_os(d$os1_LT, d$os_itt), os1_LR = f_os(d$os1_LR, d$os_itt),
  os3_LT = f_os(d$os3_LT, d$os_itt), os3_LR = f_os(d$os3_LR, d$os_itt),
  os5_LT = f_os(d$os5_LT, d$os_itt), os5_LR = f_os(d$os5_LR, d$os_itt),
  rfs1_LT = fp(d$rfs1_LT), rfs1_LR = fp(d$rfs1_LR), rfs3_LT = fp(d$rfs3_LT), rfs3_LR = fp(d$rfs3_LR),
  rfs5_LT = fp(d$rfs5_LT), rfs5_LR = fp(d$rfs5_LR),
  morb_LT = fp(d$morb_LT), morb_LR = fp(d$morb_LR),
  mort_LT = fp(d$mort_LT), mort_LR = fp(d$mort_LR), stringsAsFactors = FALSE)

total_annexe <- with(pr, data.frame(
  etude = "Total / weighted mean", n_LT = tot_sum(nAT_LT), n_LR = tot_sum(nAT_LR),
  taille_LT = tot_cell(taille_LT, nAT_LT, f1), taille_LR = tot_cell(taille_LR, nAT_LR, f1),
  os1_LT = "", os1_LR = "", os3_LT = "", os3_LR = "", os5_LT = "", os5_LR = "",
  rfs1_LT = "", rfs1_LR = "", rfs3_LT = "", rfs3_LR = "", rfs5_LT = "", rfs5_LR = "",
  morb_LT = tot_cell(morb_LT, nAT_LT, fp), morb_LR = tot_cell(morb_LR, nAT_LR, fp),
  mort_LT = tot_cell(mort_LT, nAT_LT, fp), mort_LR = tot_cell(mort_LR, nAT_LR, fp),
  stringsAsFactors = FALSE))

# Assemble : études principales, total, ligne séparatrice, études hors total
assembler <- function(f_lignes, total) {
  sep <- f_lignes(ht[1, ])[0, ]; sep[1, ] <- ""; sep$etude <- "Not included in the main analysis or total"
  hors <- f_lignes(ht)
  hors$etude <- sprintf("%s (%s)", hors$etude, hors_total[ht$etude])
  rbind(f_lignes(pr), total, sep, hors)
}
tab1 <- assembler(lignes_principal, total_principal)
tab2 <- assembler(lignes_annexe, total_annexe)

# ---------------------------------------------------------------------
# flextable : en-tête à deux niveaux, paysage
# ---------------------------------------------------------------------
mettre_en_forme <- function(df, haut, bas, largeurs, titre, notes) {
  ft <- flextable(df)
  ft <- set_header_labels(ft, values = setNames(as.list(bas), names(df)))
  ft <- add_header_row(ft, values = haut$valeurs, colwidths = haut$largeurs)
  ft <- merge_v(ft, part = "header")
  ft <- add_header_lines(ft, titre)
  i_tot <- which(startsWith(df$etude, "Total"))
  i_sep <- i_tot + 1
  ft <- merge_at(ft, i = i_sep, j = seq_along(df), part = "body")
  ft <- theme_booktabs(ft)
  ft <- fontsize(ft, size = 8, part = "all")
  ft <- font(ft, fontname = "Arial", part = "all")
  ft <- bold(ft, part = "header")
  ft <- bold(ft, i = i_tot, part = "body")
  ft <- italic(ft, i = i_sep, part = "body")
  ft <- hline(ft, i = i_tot - 1, border = fp_border(width = 0.75), part = "body")
  ft <- hline(ft, i = i_tot, border = fp_border(width = 0.75), part = "body")
  ft <- align(ft, align = "center", part = "all")
  ft <- align(ft, j = 1, align = "left", part = "all")
  ft <- align(ft, i = 1, align = "left", part = "header")
  ft <- align(ft, i = i_sep, align = "left", part = "body")
  ft <- width(ft, width = largeurs)
  ft <- set_table_properties(ft, layout = "fixed")
  ft <- add_footer_lines(ft, notes)
  ft <- fontsize(ft, size = 7, part = "footer")
  ft <- padding(ft, padding.top = 1, padding.bottom = 1, padding.left = 2, padding.right = 2, part = "all")
  ft
}

paysage <- prop_section(page_size = page_size(orient = "landscape", width = 8.27, height = 11.69),
                        page_margins = page_mar(top = 0.5, bottom = 0.5, left = 0.3, right = 0.3))

note_total <- "Total row: sum of n; other values are means weighted by the number of patients per arm (as-treated n) among the studies reporting the variable."

sortie <- Sys.getenv("TAB_OUT", "tableaux")
dir.create(sortie, showWarnings = FALSE)

ft1 <- mettre_en_forme(
  tab1,
  haut = list(valeurs = c("Study", "Region", "Period", "Design", "Population", "Neoadjuvant (LT)",
                          "NOS", "n (ITT / AT)", "Age, years", "Male, %", "N+, %", "R0, %",
                          "Vascular resection", "Dropout LT, %"),
              largeurs = c(rep(1, 7), rep(2, 5), 1, 1)),
  bas = c("Study", "Region", "Period", "Design", "Population", "Neoadjuvant (LT)", "NOS",
          "LT", "LR", "LT", "LR", "LT", "LR", "LT", "LR", "LT", "LR", "LR, n (%)", "Dropout LT, %"),
  largeurs = c(1.03, 0.72, 0.6, 0.8, 0.72, 0.78, 0.72, rep(0.6, 2), rep(0.42, 8), 0.6, 0.55),
  titre = "Table 1. Characteristics of the included studies and patients (LT vs LR for perihilar cholangiocarcinoma)",
  notes = c("n (ITT / AT): ITT = patients allocated to the strategy, including LT candidates who dropped out before transplantation; AT = as-treated (patients who were transplanted or resected).",
            "Dong: the LR arm includes resections with and without vascular resection, in both the ITT and the AT populations.",
            "Ethun: OS ITT meta-analysis based on Fig. 4A (66 LT with protocol start date vs 58 LR with tumour < 3 cm and N0).",
            "ᵃ Median; other values = mean. ᵇ Breuer included only patients without lymph node metastases on final pathology (inclusion criterion); this 0% therefore reflects patient selection and is not included in the weighted mean.",
            "R0 = 100 − R1 (− R2 when reported: Pichlmayr 4% R2). N+: lymph node metastasis as reported (pre- or post-operative assessment differs between studies).",
            "Vascular resection: number (%) of resected patients who underwent vascular resection. Dropout: % of LT candidates not transplanted; its weighted mean uses the ITT n of the LT arm (Breuer: ITT n derived from AT n and the dropout rate).",
            "Design: R, retrospective; RCT, randomised controlled trial; SC, single-centre; MC, multicentre; benchmark, multicentre benchmark cohort (Breuer).",
            "NOS: Newcastle–Ottawa Scale (0–9) for observational studies; ROBUST-RCT for the randomised trial.",
            note_total,
            "Abbreviations: LT, liver transplantation; LR, liver resection; ITT, intention-to-treat; AT, as-treated; OS, overall survival; NR, not reported."))

ft2 <- mettre_en_forme(
  tab2,
  haut = list(valeurs = c("Study", "n (AT)", "Tumour size, mm",
                          "1-year OS, %", "3-year OS, %", "5-year OS, %",
                          "1-year RFS, %", "3-year RFS, %", "5-year RFS, %",
                          "Major morbidity, %", "30-day mortality, %"),
              largeurs = c(1, rep(2, 10))),
  bas = c("Study", rep(c("LT", "LR"), 10)),
  largeurs = c(1.55, rep(0.47, 20)),
  titre = "Supplementary Table. Tumour size, overall and recurrence-free survival, morbidity and mortality (LT vs LR)",
  notes = c("Tumour size: mean or median as reported. OS: as-treated overall survival; published value when available, otherwise read from the Kaplan–Meier curve (Dong: reconstructed individual patient data, LR with and without vascular resection pooled; Giuseppucci: curve only, follow-up < 5 years). ᶜ Vibert: intention-to-treat OS (no as-treated data).",
            "RFS: as-treated recurrence-free survival, as extracted in the database (published value or read from the Kaplan–Meier curve).",
            "Major morbidity: Clavien–Dindo grade ≥ IIIa, as-treated. 30-day mortality: postoperative deaths within 30 days, as-treated.",
            "Total row: sum of n; tumour size, major morbidity and 30-day mortality = means weighted by the as-treated n of each arm among the reporting studies; survival (OS and RFS) is not summarised across studies. Descriptive values, with no inferential value.",
            "Abbreviations: LT, liver transplantation; LR, liver resection; AT, as-treated; OS, overall survival; RFS, recurrence-free survival; NR, not reported."))

save_as_docx(ft1, path = file.path(sortie, "Tableau_descriptif.docx"), pr_section = paysage)
save_as_docx(ft2, path = file.path(sortie, "Tableau_annexe.docx"),     pr_section = paysage)

print(tab1, right = FALSE); print(tab2, right = FALSE)
cat("\nÉcrit :", file.path(sortie, c("Tableau_descriptif.docx", "Tableau_annexe.docx")), "\n")
