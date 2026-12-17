###############################################################################
# S'ATRAUEN ELS IGUALS? Semblança de personalitat en parelles (TCI-R-67)
# 03. Hipòtesi 2: els anys de relació moderen la semblança en Cooperativitat
#
# Entrada : TCI_parelles_processat.csv  (sortida de 01_processament_dades.R)
# Sortida : resultats a la consola i gràfica a la carpeta grafiques/
#
# Pregunta: les parelles que porten més temps juntes s'assemblen més en CO?
#   Moderadora: anys de relació en dos grups (curta: <= 5 anys; llarga: >= 14 anys)
#   Mesura principal: diferència de la ICC(1) entre grups, per bootstrap.
#   Per comparar: diferència de la r de Pearson (parelles dona-home).
#
# Valors esperats:
#   Relació curta : 14 parelles · ICC 0,28 · ICC dona-home -0,28 · r -0,33 (12 parelles)
#   Relació llarga: 16 parelles · ICC 0,51 · ICC dona-home  0,51 · r  0,54 (16 parelles)
#   Diferència d'ICC = 0,24 (p bootstrap ~ 0,30; pot variar al tercer decimal)
#   Diferència de r  = 0,86 (z = 2,17; p = 0,015)
###############################################################################


# 0. PAQUETS I DADES ----------------------------------------------------------

if (!requireNamespace("psych", quietly = TRUE)) install.packages("psych")
library(psych)

parelles <- read.csv("TCI_parelles_processat.csv", stringsAsFactors = FALSE)
set.seed(2026)                                     # bootstrap reproduïble

# Cas extrem de la Cooperativitat (vegeu 02_hipotesi1.R)
parelles <- subset(parelles, parella != "P27")
nrow(parelles)                                     # 30 parelles


# 1. GRUPS SEGONS ELS ANYS DE RELACIÓ -----------------------------------------
# Cap parella porta entre 6 i 13 anys junta: el tall es fa en aquest buit

parelles$grup <- ifelse(parelles$anys_rel <= 5,  "Curta",
                 ifelse(parelles$anys_rel >= 14, "Llarga", NA))
stopifnot(!anyNA(parelles$grup))

aggregate(cbind(anys_rel, edat_mitj) ~ grup, data = parelles,
          FUN = function(x) round(c(mitjana = mean(x), min = min(x), max = max(x)), 1))
table(parelles$grup, parelles$tipus_parella)

# Anys de relació i edat estan molt relacionats: no se'n poden separar els efectes
cor(parelles$anys_rel, parelles$edat_mitj)         # r = 0,94


# 2. ESTANDARDITZACIÓ DE LA CO DINS DE CADA SEXE ------------------------------

co   <- c(parelles$CO_1, parelles$CO_2)
sexe <- c(parelles$sexe_1, parelles$sexe_2)
for (m in 1:2) {
  s <- parelles[[paste0("sexe_", m)]]
  parelles[[paste0("zCO_", m)]] <- (parelles[[paste0("CO_", m)]] - tapply(co, sexe, mean)[s]) /
                                   tapply(co, sexe, sd)[s]
}


# 3. SEMBLANÇA EN CO DINS DE CADA GRUP ----------------------------------------
# a) ICC(1) amb totes les parelles del grup (mesura principal)
# b) ICC(1) i r de Pearson només amb les parelles dona-home

icc1 <- function(z1, z2) ICC(cbind(z1, z2), lmer = FALSE)$results["Single_raters_absolute", ]

semblanca_grup <- function(g) {
  dd <- subset(parelles, grup == g)
  dh <- subset(dd, tipus_parella == "Dona-Home")
  icc <- icc1(dd$zCO_1, dd$zCO_2)
  r   <- cor.test(dh$zCO_1, dh$zCO_2)
  c(parelles = nrow(dd),
    ICC      = icc$ICC, ICC_inf = icc$`lower bound`, ICC_sup = icc$`upper bound`, ICC_p = icc$p,
    n_dh     = nrow(dh),
    ICC_dh   = icc1(dh$zCO_1, dh$zCO_2)$ICC,
    r        = unname(r$estimate), r_inf = r$conf.int[1], r_sup = r$conf.int[2])
}

grups <- as.data.frame(t(sapply(c("Curta", "Llarga"), semblanca_grup)))
round(grups, 3)
# Amb les parelles dona-home, ICC_dh i r tornen a coincidir. En el grup de
# relació curta, la ICC amb totes les parelles (0,28) és molt més alta que la
# de les dona-home (-0,28) per les dues parelles dona-dona, que tenen una CO
# alta i molt semblant.


# 4. MODERACIÓ: DIFERÈNCIA DE LA SEMBLANÇA ENTRE GRUPS ------------------------
# Hipòtesi: més semblança en el grup de relació llarga (llarga - curta > 0)

# a) Diferència d'ICC (mesura principal): IC del 95 % i p per bootstrap.
#    Es remostregen parelles senceres dins de cada grup, 5.000 vegades.
#    Aquí es calcula la ICC amb la fórmula de l'ANOVA (igual que psych::ICC),
#    perquè és molt més ràpid dins del bootstrap.
icc_rapida <- function(z1, z2) {
  x   <- cbind(z1, z2)
  n   <- nrow(x)
  msb <- 2 * sum((rowMeans(x) - mean(x))^2) / (n - 1)   # variància entre parelles
  msw <- sum((x - rowMeans(x))^2) / n                    # variància dins de les parelles
  (msb - msw) / (msb + msw)
}

curta  <- subset(parelles, grup == "Curta")
llarga <- subset(parelles, grup == "Llarga")
dif_icc <- function(c, l) icc_rapida(l$zCO_1, l$zCO_2) - icc_rapida(c$zCO_1, c$zCO_2)

boot <- replicate(5000, {
  dif_icc(curta[sample(nrow(curta), replace = TRUE), ],
          llarga[sample(nrow(llarga), replace = TRUE), ])
})

round(c(dif_ICC      = dif_icc(curta, llarga),
        IC_inf       = unname(quantile(boot, .025)),
        IC_sup       = unname(quantile(boot, .975)),
        p_unilateral = mean(boot <= 0)), 3)

# b) Diferència de r de Pearson (comparació): prova z de Fisher i IC del 95 %
#    pel mètode de Zou (2007)
r_c <- grups["Curta",  "r"]; n_c <- grups["Curta",  "n_dh"]
r_l <- grups["Llarga", "r"]; n_l <- grups["Llarga", "n_dh"]

z_dif <- (atanh(r_l) - atanh(r_c)) / sqrt(1 / (n_l - 3) + 1 / (n_c - 3))
dif_r <- r_l - r_c
ic_zou <- c(dif_r - sqrt((r_l - grups["Llarga", "r_inf"])^2 + (grups["Curta", "r_sup"] - r_c)^2),
            dif_r + sqrt((grups["Llarga", "r_sup"] - r_l)^2 + (r_c - grups["Curta", "r_inf"])^2))

round(c(dif_r = dif_r, IC_inf = ic_zou[1], IC_sup = ic_zou[2],
        z = z_dif, p_unilateral = 1 - pnorm(z_dif)), 3)
# La diferència de r surt significativa i la d'ICC no: la diferència ve de les
# dues parelles dona-dona del grup de relació curta, que la r no inclou.


# 5. GRÀFICA ------------------------------------------------------------------
# grafiques/H2_CO.png: totes les parelles, acolorides segons el grup.
# Blau: relació curta (cercles; triangles = parelles dona-dona).
# Malva: relació llarga (quadrats).
# Línies: tendència de totes les parelles (discontínua) i de cada grup.

dir.create("grafiques", showWarnings = FALSE)

blau <- "#5496d4"; malva <- "#a8628e"; gris <- "#5f5f5f"; fosc <- "#333333"
coma <- function(x) sub(".", ",", sprintf("%.2f", x), fixed = TRUE)

x  <- parelles$CO_1
y  <- parelles$CO_2
es_curta <- parelles$grup == "Curta"
dh       <- parelles$tipus_parella == "Dona-Home"
icc_30   <- icc1(parelles$zCO_1, parelles$zCO_2)$ICC
rang     <- range(c(x, y)) + c(-1.5, 1.5)
marques  <- seq(ceiling(rang[1] / 5) * 5, floor(rang[2] / 5) * 5, by = 5)
forma    <- ifelse(es_curta, ifelse(dh, 21, 24), 22)

png("grafiques/H2_CO.png", width = 7.6, height = 9.4, units = "in", res = 300, pointsize = 16)
layout(matrix(1:2), heights = c(1, 0.32))

# Gràfica
par(mar = c(4.5, 4.8, 2.6, 1.5))
plot(NA, xlim = rang, ylim = rang, asp = 1, axes = FALSE, xlab = "", ylab = "",
     xaxs = "i", yaxs = "i")
abline(v = marques, h = marques, col = "#e6e6e6")
abline(lm(y ~ x), col = fosc, lwd = 2.4, lty = 2)                         # totes
abline(lm(y[es_curta]  ~ x[es_curta]),  col = blau,  lwd = 2.8)            # curta
abline(lm(y[!es_curta] ~ x[!es_curta]), col = malva, lwd = 2.8)            # llarga
points(x, y, pch = forma, bg = ifelse(es_curta, blau, malva), col = "white",
       lwd = 1.3, cex = ifelse(forma == 24, 1.7, 1.5))
axis(1, at = marques, lwd = 0, col.axis = gris, line = -0.5)
axis(2, at = marques, lwd = 0, col.axis = gris, line = -0.5, las = 1)
box(bty = "l", col = "#bdbdbd")
mtext("Persona 1: Cooperativitat (puntuació directa)", side = 1, line = 2.6, col = gris)
mtext("Persona 2: Cooperativitat (puntuació directa)", side = 2, line = 2.8, col = gris)
mtext("Semblança en CO segons els anys de relació", side = 3, line = 0.8, adj = 0)

# Llegenda
par(mar = c(0, 0, 0, 0))
plot.new()
legend("topleft", inset = c(0.02, 0), bty = "n", cex = 0.95, seg.len = 2.6,
       legend = c(sprintf("Relació curta (\u2264 5 anys): %d parelles, ICC = %s",
                          sum(es_curta), coma(grups["Curta", "ICC"])),
                  sprintf("Relació llarga (\u2265 14 anys): %d parelles, ICC = %s",
                          sum(!es_curta), coma(grups["Llarga", "ICC"])),
                  sprintf("Totes les parelles: %d, ICC = %s", nrow(parelles), coma(icc_30)),
                  "Parella dona\u2013dona (relació curta)"),
       pch = c(21, 22, NA, 24), pt.bg = c(blau, malva, NA, blau), pt.cex = c(1.5, 1.4, NA, 1.7),
       col = c(blau, malva, fosc, "white"), lty = c(1, 1, 2, NA), lwd = c(2.8, 2.8, 2.4, 1))
dev.off()
