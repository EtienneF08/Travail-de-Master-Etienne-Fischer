# =====================================================================
# Courbe KM combinée EXPLORATOIRE : OS AT, LT vs LR (IPD reconstruites poolées)
# Études : Breuer, Dong, Ethun, Giuseppucci, Hidalgo, Iwatsuki, Pichlmayr,
#          Robles
#   - Croome exclu (chevauche Dong, Mayo Rochester)
#   - Poletto exclu (compare la reconstruction vasculaire)
#   - Vibert exclu (seule la courbe OS ITT existe, pas d'AT)
# NB : pooling naïf (patients empilés sans tenir compte de l'étude) -> descriptif
#      seulement ; HR stratifié par étude donné à titre indicatif.
# Sortie : results/meta/KM_combinee_OS_AT.png
# =====================================================================

library(survival)

# Études retenues, avec année de publication (ordre chronologique)
etudes <- c(Pichlmayr = 1996, Iwatsuki = 1998, Hidalgo = 2007, Robles = 2010,
            Ethun = 2018, Breuer = 2022, Dong = 2025, Giuseppucci = 2026)
ipd_all <- do.call(rbind, lapply(names(etudes), function(e)
  read.csv(file.path("data/IPD", paste0(e, "_OS_AT.csv")))))
ipd_all$groupe <- factor(ipd_all$groupe, levels = c("LR", "LT"))

HORIZON <- 60                       # mois (la plupart des courbes s'arrêtent à 5 ans)
COUL    <- c(LR = "#2166AC", LT = "#B2182B")

km_combinee <- function(ipd, png_out, titre) {
  # Troncature administrative à 60 mois
  ipd$status <- ifelse(ipd$time > HORIZON, 0, ipd$status)
  ipd$time   <- pmin(ipd$time, HORIZON)

  # La stratification exige la colonne etude, avec une valeur par étude incluse
  stopifnot("etude" %in% names(ipd), !anyNA(ipd$etude),
            setequal(unique(ipd$etude), names(etudes)))

  fit <- survfit(Surv(time, status) ~ groupe, data = ipd)
  # Log-rank non stratifié (patients mélangés) : console seulement, pour comparaison
  p_lr <- 1 - pchisq(survdiff(Surv(time, status) ~ groupe, data = ipd)$chisq, df = 1)
  # Log-rank et Cox stratifiés par étude (affichés dans la figure)
  p_lr_strat <- 1 - pchisq(survdiff(Surv(time, status) ~ groupe + strata(etude), data = ipd)$chisq, df = 1)
  cx  <- coxph(Surv(time, status) ~ groupe + strata(etude), data = ipd)
  hr  <- exp(c(coef(cx), confint(cx)))
  p_cox <- summary(cx)$coefficients[1, "Pr(>|z|)"]
  fmt_p <- function(p) if (p < 1e-4) "p < 0.0001" else sprintf("p = %s", format(signif(p, 2), scientific = FALSE))

  s <- summary(fit, times = c(12, 36, 60), extend = TRUE)
  tab <- data.frame(groupe = sub("groupe=", "", s$strata), mois = s$time,
                    survie = round(100 * s$surv, 1),
                    IC_inf = round(100 * s$lower, 1), IC_sup = round(100 * s$upper, 1),
                    n_risque = s$n.risk)

  # Dimensions en pixels (300 dpi : 1 ligne de marge = 60 px). La zone de la courbe garde
  # les proportions d'origine (PNG 2640 px de large, panneau courbe = 4 / (4 + 1.25 + 1.15) de 2050 * 1.2 px,
  # marges 3 + 5 lignes en hauteur, 10 + 5 en largeur) mais est agrandie d'un facteur ECHELLE ;
  # le texte et les panneaux du bas gardent leur taille en pixels.
  ECHELLE <- 1.3
  L <- 60
  h0 <- 2050 * 1.2; tot0 <- (4 + 1.25 + 1.15)
  zone_w <- (2640 - 15 * L) * ECHELLE
  zone_h <- (h0 * 4 / tot0 - 8 * L) * ECHELLE
  h_courbe <- zone_h + (5 + 1.5) * L
  h_risque <- h0 * 1.25 / tot0
  h_etudes <- h0 * 1.15 / tot0
  png(png_out, width = zone_w + 15 * L, height = h_courbe + h_risque + h_etudes, res = 300)
  layout(matrix(1:3), heights = c(h_courbe, h_risque, h_etudes))
  par(mar = c(5, 10, 1.5, 5), cex = 1)   # layout() réduit cex à 0.66 : on le remet à 1
  plot(fit, col = COUL[c("LR", "LT")], lwd = 2, conf.int = FALSE, lty = 1,
       mark.time = TRUE, cex = 0.6, xmax = HORIZON, xaxt = "n", las = 1, cex.axis = 1.2, cex.lab = 1.3,
       xlab = "Months", ylab = "Overall survival")
  axis(1, at = seq(0, HORIZON, 12), cex.axis = 1.2)
  abline(v = c(12, 36, 60), col = "grey85", lty = 3)
  ns <- table(ipd$groupe); ev <- tapply(ipd$status, ipd$groupe, sum)
  legend("topright", bty = "n", lwd = 2, cex = 1.1, col = COUL[c("LT", "LR")],
         legend = c(sprintf("LT (n = %d, %d deaths)", ns["LT"], ev["LT"]),
                    sprintf("LR (n = %d, %d deaths)", ns["LR"], ev["LR"])))
  legend("bottomleft", bty = "n", cex = 0.95,
         legend = c(sprintf("HR LT vs LR (Cox stratified by study): %.2f [%.2f–%.2f]; %s",
                            hr[1], hr[2], hr[3], fmt_p(p_cox)),
                    sprintf("Stratified log-rank: %s", fmt_p(p_lr_strat))))

  # Table des patients à risque
  t_ar <- seq(0, HORIZON, 12)
  nr <- summary(fit, times = t_ar, extend = TRUE)
  par(mar = c(1, 10, 2, 5))
  plot(NA, xlim = c(0, HORIZON), ylim = c(0.5, 2.5), axes = FALSE, xlab = "", ylab = "")
  title(main = "Number at risk", cex.main = 1.2, adj = 0)
  # Une valeur par temps, centrée sur la graduation (sans bordures)
  for (i in 1:2) {
    g <- c("LT", "LR")[i]
    text(-9, 3 - i, g, col = COUL[g], font = 2, cex = 1.2, xpd = NA)
    text(t_ar, 3 - i, nr$n.risk[nr$strata == paste0("groupe=", g)], col = COUL[g], cex = 1.2, xpd = NA)
  }

  # Études incluses (n LT / n LR)
  n_et <- table(factor(ipd$etude, levels = names(etudes)), ipd$groupe)
  lib  <- sprintf("%s %d (LT %d / LR %d)", names(etudes), etudes, n_et[, "LT"], n_et[, "LR"])
  par(mar = c(0.5, 10, 2, 5))
  plot(NA, xlim = c(0, 1), ylim = c(0, 1), axes = FALSE, xlab = "", ylab = "")
  title(main = sprintf("Included studies (k = %d)", length(etudes)), cex.main = 1.2, adj = 0)
  text(rep(c(0, 0.55), each = 4), rep(c(0.85, 0.62, 0.39, 0.16), 2), lib, adj = 0, cex = 1, xpd = NA)
  dev.off()

  list(survie = tab, HR = hr, p_logrank = p_lr, p_logrank_strat = p_lr_strat, p_cox = p_cox)
}

res <- km_combinee(ipd_all, "results/meta/KM_combinee_OS_AT.png",
                   "Pooled OS (as-treated, exploratory) – LT vs LR (8 studies)")

print(res$survie); print(round(res$HR, 2))
cat("\nComparaison des p-values :\n",
    "  log-rank non stratifié (patients mélangés) :", format.pval(res$p_logrank, digits = 3), "\n",
    "  log-rank stratifié par étude              :", format.pval(res$p_logrank_strat, digits = 3), "\n",
    "  Cox stratifié par étude (Wald)            :", format.pval(res$p_cox, digits = 3), "\n")
