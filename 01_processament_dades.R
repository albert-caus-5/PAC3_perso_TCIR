###############################################################################
# S'ATRAUEN ELS IGUALS? Semblança de personalitat en parelles (TCI-R-67)
# 01. Depuració i processament de les dades
#
# Entrada : 00_Raw_questionaire_TCI-R.csv  exportació original de Microsoft Forms
#                                           (una fila per PERSONA)
# Sortida : TCI_parelles_processat.csv     una fila per PARELLA (mostra final)
#
# Valors esperats en executar-lo:
#   83 respostes -> 33 parelles completes (66 persones), 17 persones sense parella
#   -> 31 parelles vàlides (62 persones): 29 dona-home i 2 dona-dona
#   Alfa de Cronbach: NS = 0,49 · HA = 0,68 · RD = 0,80 · CO = 0,63
###############################################################################


# 0. PAQUETS ------------------------------------------------------------------

if (!requireNamespace("psych", quietly = TRUE)) install.packages("psych")
library(psych)


# 1. LECTURA I SELECCIÓ DE LES DADES ------------------------------------------

brut <- read.csv("00_Raw_questionaire_TCI-R.csv",
                 fileEncoding     = "UTF-8-BOM",   # el fitxer de Forms porta BOM
                 check.names      = FALSE,
                 stringsAsFactors = FALSE)

stopifnot(ncol(brut) == 45)                       # 9 columnes inicials + 36 preguntes
cat("Respostes rebudes:", nrow(brut), "\n")

# Columnes del fitxer de Forms:
#   1 a 5 = identificador, hores de resposta, correu i nom (no es fan servir)
#   6 = codi de parella · 7 = sexe · 8 = edat · 9 = anys de relació
#   10 a 45 = preguntes 5 a 40 del qüestionari (32 ítems del TCI-R-67 + 4 de control)
items <- paste0("q", 5:40)

dades <- data.frame(
  id_resposta = seq_len(nrow(brut)),             # ordre en què es va respondre
  parella     = brut[[6]],
  sexe        = brut[[7]],
  edat        = as.numeric(brut[[8]]),
  anys_rel    = as.numeric(brut[[9]]),
  brut[, 10:45],
  stringsAsFactors = FALSE
)
names(dades)[6:41] <- items

# Codis de parella: majúscules i sense espais (alguns participants van escriure
# minúscules) i dues correccions confirmades amb els participants
dades$parella <- toupper(gsub("\\s", "", dades$parella))
correccions <- c(SOL27 = "AJS123", MOM33 = "MAM33")
a_corregir  <- dades$parella %in% names(correccions)
dades$parella[a_corregir] <- correccions[dades$parella[a_corregir]]


# 2. RESPOSTES DE TEXT A VALORS NUMÈRICS (1-5) ---------------------------------

likert <- c("Muy en desacuerdo"              = 1,
            "En desacuerdo"                  = 2,
            "Ni de acuerdo ni en desacuerdo" = 3,
            "De acuerdo"                     = 4,
            "Muy de acuerdo"                 = 5)

dades[items] <- lapply(dades[items], function(x) unname(likert[trimws(x)]))
stopifnot(!anyNA(dades[items]))                   # cap resposta buida ni estranya


# 3. ERRORS ALS ÍTEMS DE CONTROL ----------------------------------------------
# Resposta que s'havia de marcar a cada ítem de control

control <- c(q9 = 4, q21 = 1, q28 = 2, q37 = 3)
dades$errors_control <- rowSums(sapply(names(control),
                                       function(q) dades[[q]] != control[q]))
table(dades$errors_control)


# 4. CRITERI D'INCLUSIÓ: PARELLA COMPLETA -------------------------------------
# Només es conserven els codis que tenen exactament dues persones

n_codi <- table(dades$parella)
stopifnot(all(n_codi <= 2))                       # cap codi repetit més de dos cops

dades$te_parella <- dades$parella %in% names(n_codi)[n_codi == 2]
parelles <- subset(dades, te_parella)

cat("Persones sense parella (excloses):", sum(!dades$te_parella), "\n")
cat("Parelles completes:", nrow(parelles) / 2, "(", nrow(parelles), "persones )\n")


# 5. CRITERI D'EXCLUSIÓ: ÍTEMS DE CONTROL -------------------------------------
# S'exclou tota la parella si algun membre té 2 errors o més

parelles$max_errors_parella <- ave(parelles$errors_control, parelles$parella, FUN = max)
mostra <- subset(parelles, max_errors_parella < 2)

cat("Parelles excloses per errors de control:", (nrow(parelles) - nrow(mostra)) / 2, "\n")
cat("Mostra final:", nrow(mostra) / 2, "parelles (", nrow(mostra), "persones )\n")


# 6. PUNTUACIÓ DE LES ESCALES -------------------------------------------------

# Preguntes del qüestionari que formen cada dimensió (8 ítems cadascuna)
escales <- list(
  NS = c( 5,  7, 10, 11, 15, 22, 25, 40),   # Recerca de Novetat
  HA = c(12, 14, 16, 19, 24, 30, 31, 32),   # Evitació del Dany
  RD = c( 6, 17, 18, 20, 23, 26, 33, 34),   # Dependència de la Recompensa
  CO = c( 8, 13, 27, 29, 35, 36, 38, 39)    # Cooperativitat
)

# Ítems revertits (puntuen al revés): 6 - resposta
revertits <- paste0("q", c(10, 25, 40,                # NS
                           12, 16,                    # HA
                           17, 20, 23, 26, 34,        # RD
                           8, 13, 27, 29, 36))        # CO
mostra[revertits] <- 6 - mostra[revertits]

# Puntuació de cada dimensió = suma dels seus 8 ítems (rang 8-40)
for (e in names(escales)) {
  mostra[[e]] <- rowSums(mostra[paste0("q", escales[[e]])])
}


# 7. FIABILITAT (ALFA DE CRONBACH, 62 PERSONES) -------------------------------

alfes <- sapply(escales, function(it) {
  alpha(mostra[paste0("q", it)], check.keys = FALSE, warnings = FALSE)$total$raw_alpha
})
round(alfes, 2)


# 8. ORDRE DELS MEMBRES DE LA PARELLA -----------------------------------------
# Membre 1 = la dona i membre 2 = l'home.
# Si els dos membres són del mateix sexe, el membre 1 és el de més edat
# (i, si també tenen la mateixa edat, el que va respondre primer).
# Aquest ordre no afecta la ICC(1), que tracta els dos membres com a intercanviables.

mostra$ordre_sexe <- ifelse(mostra$sexe == "Femenino", 1, 2)
mostra <- mostra[order(mostra$parella, mostra$ordre_sexe, -mostra$edat, mostra$id_resposta), ]
mostra$membre <- ave(seq_len(nrow(mostra)), mostra$parella, FUN = seq_along)


# 9. FORMAT AMPLE: UNA FILA PER PARELLA ---------------------------------------
# Cada variable de la persona apareix dues vegades: _1 (membre 1) i _2 (membre 2)

vars_persona <- c("sexe", "edat", "anys_rel", "errors_control", items, names(escales))

membre1 <- mostra[mostra$membre == 1, c("parella", vars_persona)]
membre2 <- mostra[mostra$membre == 2, c("parella", vars_persona)]
names(membre1)[-1] <- paste0(names(membre1)[-1], "_1")
names(membre2)[-1] <- paste0(names(membre2)[-1], "_2")

dades_parella <- merge(membre1, membre2, by = "parella")

# Variables de la parella
dades_parella$tipus_parella <- ifelse(dades_parella$sexe_1 == dades_parella$sexe_2,
                                      "Mateix sexe", "Dona-Home")
# Anys de relació: nombre enter; si els dos membres no diuen el mateix, el més gran
dades_parella$anys_rel  <- as.integer(round(pmax(dades_parella$anys_rel_1,
                                                 dades_parella$anys_rel_2)))
dades_parella$edat_mitj <- (dades_parella$edat_1 + dades_parella$edat_2) / 2

stopifnot(nrow(dades_parella) == nrow(mostra) / 2)   # una fila per parella
table(dades_parella$tipus_parella)

# Ordre de les columnes: variables de la parella, dades de les dues persones,
# respostes als ítems i puntuacions (intercalades: q5_1, q5_2, q6_1, q6_2...)
intercalar <- function(v) as.vector(rbind(paste0(v, "_1"), paste0(v, "_2")))

ordre_columnes <- c("parella", "tipus_parella", "anys_rel", "edat_mitj",
                    intercalar(c("sexe", "edat", "anys_rel", "errors_control")),
                    intercalar(items),
                    intercalar(names(escales)))

stopifnot(setequal(ordre_columnes, names(dades_parella)))   # no es perd cap columna
dades_parella <- dades_parella[, ordre_columnes]


# 10. DESAR LA BASE DE DADES PROCESSADA ---------------------------------------
# Els ítems ja estan invertits i les puntuacions NS, HA, RD i CO ja estan calculades

write.csv(dades_parella, "TCI_parelles_processat.csv", row.names = FALSE, fileEncoding = "UTF-8")
