###############################################################################
# S'ATRAUEN ELS IGUALS? Semblança de personalitat en parelles (TCI-R-67)
# 02. Hipòtesi 1: semblança dins la parella en NS, HA, RD i CO
#
# Entrada : TCI_parelles_processat.csv  (sortida de 01_processament_dades.R)
# Sortida : resultats a la consola i gràfiques a la carpeta grafiques/
#
# Mesura principal: ICC(1) amb totes les parelles, com Le Bon et al. (2013).
# Per comparar, també es calcula la r de Pearson, que només es pot fer amb les
# parelles dona-home, i la ICC(1) amb aquestes mateixes parelles: totes dues
# donen pràcticament el mateix valor.
# Cada dimensió s'analitza per separat (sense correcció per comparacions
# múltiples) i després es compara l'ordre amb el de Le Bon et al. (2013).
#
# Valors esperats:
#   Parelles               : NS, HA, RD = 31 · CO = 30 (s'exclou P27)
#   ICC(1), totes          : NS -0,15 · HA 0,13 · RD -0,04 · CO 0,36 (p = 0,023)
#   ICC(1), dona-home      : NS -0,17 · HA 0,10 · RD -0,06 · CO 0,18
#   r de Pearson, dona-home: NS -0,18 · HA 0,08 · RD -0,07 · CO 0,19
###############################################################################


# 0. PAQUETS I DADES ----------------------------------------------------------

if (!requireNamespace("psych", quietly = TRUE)) install.packages("psych")
library(psych)

parelles   <- read.csv("TCI_parelles_processat.csv", stringsAsFactors = FALSE)
dimensions <- c("NS", "HA", "RD", "CO")

# Casos extrems exclosos de cada dimensió.
# P27 només s'exclou de la Cooperativitat: puntuació a més de 2,5 DE de la
# mitjana del seu sexe (z = -2,66), distància de Cook superior a 1 i un error
# als ítems de control. Al final de l'apartat 5 hi ha el resultat sense excloure-la.
exclosos <- list(NS = character(0), HA = character(0), RD = character(0), CO = "P27")

dades_dim <- lapply(setNames(dimensions, dimensions),
                    function(d) subset(parelles, !parella %in% exclosos[[d]]))
sapply(dades_dim, nrow)                            # parelles de cada anàlisi


# 1. DESCRIPTIUS PER SEXE -----------------------------------------------------

descriptius <- t(sapply(dimensions, function(d) {
  dd     <- dades_dim[[d]]
  valors <- c(dd[[paste0(d, "_1")]], dd[[paste0(d, "_2")]])
  sexe   <- c(dd$sexe_1, dd$sexe_2)
  c(M_dones   = mean(valors[sexe == "Femenino"]),  DE_dones = sd(valors[sexe == "Femenino"]),
    M_homes   = mean(valors[sexe == "Masculino"]), DE_homes = sd(valors[sexe == "Masculino"]),
    p_Shapiro = shapiro.test(valors)$p.value)
}))
round(descriptius, 3)


# 2. ESTANDARDITZACIÓ DINS DE CADA SEXE ---------------------------------------
# Cada puntuació es passa a z amb la mitjana i la DE del seu sexe, perquè les
# diferències entre dones i homes no afectin la semblança.

estandarditzar <- function(dd, d) {
  valors  <- c(dd[[paste0(d, "_1")]], dd[[paste0(d, "_2")]])
  sexe    <- c(dd$sexe_1, dd$sexe_2)
  mitjana <- tapply(valors, sexe, mean)
  de      <- tapply(valors, sexe, sd)
  for (m in 1:2) {
    s <- dd[[paste0("sexe_", m)]]
    dd[[paste0("z", d, "_", m)]] <- (dd[[paste0(d, "_", m)]] - mitjana[s]) / de[s]
  }
  dd
}

for (d in dimensions) dades_dim[[d]] <- estandarditzar(dades_dim[[d]], d)

# ICC(1) a partir de les puntuacions z dels dos membres
icc1 <- function(z1, z2) ICC(cbind(z1, z2), lmer = FALSE)$results["Single_raters_absolute", ]


# 3. SEMBLANÇA PER DIMENSIÓ ---------------------------------------------------
# a) ICC(1) amb totes les parelles (mesura principal)
# b) ICC(1) només amb les parelles dona-home
# c) r de Pearson amb les parelles dona-home: en les parelles del mateix sexe
#    l'ordre dels membres és arbitrari i la r canviaria si es canviés l'ordre
# p unilateral, perquè la hipòtesi preveu semblança positiva

semblanca <- function(d) {
  dd <- dades_dim[[d]]
  dh <- subset(dd, tipus_parella == "Dona-Home")
  z1 <- paste0("z", d, "_1"); z2 <- paste0("z", d, "_2")

  icc    <- icc1(dd[[z1]], dd[[z2]])
  icc_dh <- icc1(dh[[z1]], dh[[z2]])
  r_bil  <- cor.test(dh[[z1]], dh[[z2]])
  r_uni  <- cor.test(dh[[z1]], dh[[z2]], alternative = "greater")

  c(parelles = nrow(dd),
    ICC      = icc$ICC, ICC_inf = icc$`lower bound`, ICC_sup = icc$`upper bound`, ICC_p = icc$p,
    n_dh     = nrow(dh),
    ICC_dh   = icc_dh$ICC,
    r        = unname(r_bil$estimate), r_inf = r_bil$conf.int[1], r_sup = r_bil$conf.int[2],
    r_p      = r_uni$p.value)
}

resultats <- as.data.frame(t(sapply(dimensions, semblanca)))
round(resultats, 3)
# Amb les mateixes parelles (dona-home), ICC_dh i r són pràcticament iguals.
# A la CO, la ICC amb totes les parelles (0,36) és més alta perquè les dues
# parelles dona-dona tenen una CO alta i molt semblant.


# 4. COMPARACIÓ DE L'ORDRE AMB LE BON ET AL. (2013) ---------------------------

le_bon <- c(NS = 0.334, HA = 0.052, RD = 0.350, CO = 0.432)

data.frame(posicio       = 1:4,
           esperat_LeBon = names(sort(le_bon, decreasing = TRUE)),
           observat_ICC  = rownames(resultats)[order(resultats$ICC, decreasing = TRUE)])


# 5. COMPROVACIONS DE ROBUSTESA -----------------------------------------------

# a) Influència de cada parella: ICC traient les parelles d'una en una
influencia <- do.call(rbind, lapply(dimensions, function(d) {
  dd  <- dades_dim[[d]]
  z   <- cbind(dd[[paste0("z", d, "_1")]], dd[[paste0("z", d, "_2")]])
  icc <- sapply(seq_len(nrow(z)), function(f)
    ICC(z[-f, ], lmer = FALSE)$results["Single_raters_absolute", "ICC"])
  data.frame(dimensio = d, ICC_min = round(min(icc), 3), ICC_max = round(max(icc), 3),
             parella_mes_influent = dd$parella[which.max(abs(icc - resultats[d, "ICC"]))])
}))
influencia
# CO: la ICC es manté sempre positiva (entre 0,28 i 0,51)

# b) Anàlisi de sensibilitat: CO amb les 31 parelles (sense excloure P27)
co_31 <- estandarditzar(parelles, "CO")
icc1(co_31$zCO_1, co_31$zCO_2)
# Ha de donar ICC = 0,10 (p = 0,29)


# 6. GRÀFIQUES ---------------------------------------------------------------
# Una imatge per dimensió (grafiques/H1_NS.png, H1_HA.png, H1_RD.png, H1_CO.png).
# Cada punt és una parella: puntuació directa de la persona 1 (eix X) i de la
# persona 2 (eix Y). La línia és la tendència (regressió lineal).

dir.create("grafiques", showWarnings = FALSE)

fons  <- "#f2f7fc"; reixa <- "#dbe4ee"; eix   <- "#b8c4d0"; gris <- "#5f5f5f"
blau  <- "#5496d4"; malva <- "#a8628e"; linia <- "#4d4d4d"

noms <- c(NS = "Recerca de Novetat", HA = "Evitació del Dany",
          RD = "Dependència de la Recompensa", CO = "Cooperativitat")

for (d in dimensions) {
  dd <- dades_dim[[d]]
  x  <- dd[[paste0(d, "_1")]]
  y  <- dd[[paste0(d, "_2")]]
  dh <- dd$tipus_parella == "Dona-Home"
  rang    <- range(c(x, y)) + c(-2.5, 2.5)                   # mateixa escala als dos eixos
  marques <- seq(ceiling(rang[1] / 5) * 5, floor(rang[2] / 5) * 5, by = 5)

  png(file.path("grafiques", paste0("H1_", d, ".png")),
      width = 5.2, height = 5.8, units = "in", res = 300, pointsize = 14, bg = fons)
  layout(matrix(1:2), heights = c(1, 0.1))

  # Gràfica
  par(mar = c(4.2, 4.2, 2.6, 1))
  plot(NA, xlim = rang, ylim = rang, asp = 1, axes = FALSE, xlab = "", ylab = "",
       xaxs = "i", yaxs = "i")
  abline(v = marques, h = marques, col = reixa)
  abline(lm(y ~ x), col = linia, lwd = 2.6)                                   # tendència
  points(x[dh],  y[dh],  pch = 21, bg = blau,  col = "white", cex = 1.6, lwd = 1.3)
  points(x[!dh], y[!dh], pch = 24, bg = malva, col = "white", cex = 1.8, lwd = 1.3)
  axis(1, at = marques, lwd = 0, col.axis = gris, line = -0.5)
  axis(2, at = marques, lwd = 0, col.axis = gris, line = -0.5, las = 1)
  box(bty = "l", col = eix)
  mtext("Persona 1", side = 1, line = 2.4, col = gris)
  mtext("Persona 2", side = 2, line = 2.6, col = gris)
  mtext(noms[d], side = 3, line = 0.8, adj = 0, font = 2, cex = 1.3)

  # Llegenda
  par(mar = c(0, 0, 0, 0))
  plot.new()
  legend("center", legend = c("Dona\u2013home", "Dona\u2013dona", "Tendència"),
         pch = c(21, 24, NA), pt.bg = c(blau, malva, NA), col = c("white", "white", linia),
         lty = c(NA, NA, 1), lwd = 2.6, pt.cex = c(1.6, 1.8, NA), pt.lwd = 1.3,
         horiz = TRUE, bty = "n", cex = 0.95)
  dev.off()
}
