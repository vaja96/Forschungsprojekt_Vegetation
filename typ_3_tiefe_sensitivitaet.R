# ============================================================================
# TIEFENAUSWERTUNG HOLLING TYP III (Chiemsee)
#
# Tiefen: -0.5, -1.5, -3, -5 m
# Szenarien: MaxGrazing x HGrazing, PGrazing = 2 (nur Typ III)
#
# Abbildung 1: Anteil gestorbener Art-Tiefen und relative Sommerbiomasse je Tiefe
# Abbildung 2: Verlorene Biomasse [g m-2] je Tiefe, aufgeteilt in
#                - direkt gefressen
#                - sonstige Verluste (Bilanzrest, indirekte Effekte)
#
# Bilanz (pro Art-Tiefe, am Tag des Kontrollmaximums):
#   Verlust   = Biomasse_Kontrolle(Peak) - Biomasse_Szenario(Peak)
#   gefressen = kumulierter Fraß vom Jahresanfang bis zum Peak-Tag
#   sonstige  = Verlust - gefressen
#
# WICHTIG: Das Skript immer komplett von oben ausführen, damit alle Objekte
# zur selben Schwelle (thr_alive) gehören.
# ============================================================================
library(data.table)
library(ggplot2)
library(scales)

# ============================================================================
# 1. EINSTELLUNGEN
# ============================================================================
wd <- "c:/Users/vajah/Lokale Dokumente/Github/ForschVeg-MGM/master-MGM"

run_ctrl <- "final_chiemsee_425_control"
prefix   <- "final_chiemsee_425"

# --- Auswahl der Läufe -------------------------------------------------------
g_use <- c(1, 2, 4, 8, 16)  # MaxGrazing
H_use <- c(50, 100, 200)    # HGrazing
p_use <- 2                  # PGrazing

# --- Definitionen ------------------------------------------------------------
day_from  <- 152            # 1. Juni
day_to    <- 273            # 30. September
thr_alive <- 1.0            # g m-2: Sommermittel <= Schwelle gilt als tot

# Abbildung 2: gleiche y-Achse für alle Tiefen (FALSE) oder je Tiefe eigene (TRUE)
free_y <- FALSE

# mögliche Namen der Fraß-Spalte (erste passende wird genommen)
herb_candidates <- c("herbivory", "consumed", "consumed_herb", "grazing")

out_dir <- file.path(wd, "output_analysis/typ3_tiefe", "auswertung_tiefe_typ3_seinsitivitaetsanalyse")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

key <- c("lakeID", "speciesID", "depth")

# ============================================================================
# 2. EINLESEN
# ============================================================================
read_full <- function(run, need_herb = FALSE) {
  f <- file.path(wd, "output", run, "all_res.rds")
  if (!file.exists(f)) stop("Datei nicht gefunden: ", f)
  x <- readRDS(f)
  setDT(x)

  miss <- setdiff(c(key, "day", "biomass"), names(x))
  if (length(miss) > 0) stop(run, ": Spalten fehlen: ", paste(miss, collapse = ", "))

  if (need_herb) {
    hc <- intersect(herb_candidates, names(x))
    if (length(hc) == 0) {
      stop(run, ": keine Fraß-Spalte gefunden. Vorhanden: ",
           paste(names(x), collapse = ", "))
    }
    x[, herbivory := x[[hc[1]]]]
  } else {
    x[, herbivory := 0]
  }
  x[is.na(herbivory), herbivory := 0]

  x[, depth := round(as.numeric(depth), 3)]
  # mehrere Zeilen pro Art/Tiefe/Tag (Superindividuen) aufsummieren
  x[, .(biomass = sum(biomass, na.rm = TRUE),
        herbivory = sum(herbivory, na.rm = TRUE)),
    by = c(key, "day")]
}

# ============================================================================
# 3. SZENARIEN FINDEN (nur Typ III)
# ============================================================================
runs <- list.dirs(file.path(wd, "output"), full.names = FALSE, recursive = FALSE)
pat  <- paste0("^", prefix, "_t3_g([0-9.]+)_H([0-9.]+)_p([0-9.]+)$")
m    <- regmatches(runs, regexec(pat, runs))
ok   <- which(lengths(m) > 0)

scen <- rbindlist(lapply(ok, function(i) {
  x <- m[[i]]
  data.table(run = runs[i], MaxGrazing = as.numeric(x[2]),
             HGrazing = as.numeric(x[3]), PGrazing = as.numeric(x[4]))
}))

scen <- scen[MaxGrazing %in% g_use & HGrazing %in% H_use & PGrazing %in% p_use]
scen <- scen[file.exists(file.path(wd, "output", run, "all_res.rds"))]
setorder(scen, HGrazing, MaxGrazing)

erwartet <- length(g_use) * length(H_use)
message("Gefundene Szenarien: ", nrow(scen), " (erwartet: ", erwartet, ")")
if (nrow(scen) < erwartet) {
  fehlt <- fsetdiff(CJ(MaxGrazing = g_use, HGrazing = H_use),
                    scen[, .(MaxGrazing, HGrazing)])
  warning("Fehlende Kombinationen:\n", paste(capture.output(print(fehlt)), collapse = "\n"))
}
if (nrow(scen) == 0) stop("Keine passenden Szenarien gefunden.")

# ============================================================================
# 4. KONTROLLE
# ============================================================================
message("Lese Kontrolle: ", run_ctrl)
ctrl <- read_full(run_ctrl)

ctrl_s <- ctrl[, {
  s  <- day >= day_from & day <= day_to
  pk <- which.max(biomass)
  list(bio_ctrl    = mean(biomass[s], na.rm = TRUE),   # Sommermittel
       pk_day      = day[pk],                          # Tag des Maximums
       bio_ctrl_pk = biomass[pk])                      # Biomasse am Maximum
}, by = key]

ctrl_s <- ctrl_s[!is.na(bio_ctrl) & bio_ctrl > thr_alive]   # nur lebende Art-Tiefen
common <- ctrl_s[, .(nd = uniqueN(depth)), by = speciesID][nd == uniqueN(ctrl_s$depth), speciesID]
message("Arten in allen Tiefen: ", length(common))
ctrl_s <- ctrl_s[speciesID %in% common]
ctrl_d <- ctrl[, .(lakeID, speciesID, depth, day, biomass_ctrl = biomass)]
rm(ctrl); gc()

message("Schwelle: ", thr_alive, " g m-2")
message("Bewertet werden ", nrow(ctrl_s), " Art-Tiefe-Kombinationen (",
        uniqueN(ctrl_s$speciesID), " Arten)")
print(ctrl_s[, .(n_arten_in_kontrolle = .N), by = depth][order(-depth)])

# ============================================================================
# 5. SZENARIEN AUSWERTEN (je Tiefe)
# ============================================================================
res <- rbindlist(lapply(seq_len(nrow(scen)), function(i) {
  p <- scen[i]
  message("[", i, "/", nrow(scen), "] ", p$run)

 x <- read_full(p$run, need_herb = TRUE)
x <- merge(x, ctrl_d, by = c(key, "day"))
x <- merge(x, ctrl_s[, ..key], by = key)          # nur Referenz-Art-Tiefen
setorderv(x, c(key, "day"))
x[, eaten_cum := cumsum(pmax(herbivory, 0)), by = key]

d <- x[, {
  s <- day >= day_from & day <= day_to
  list(bio_summer = mean(biomass[s], na.rm = TRUE),
       loss       = mean((biomass_ctrl - biomass)[s], na.rm = TRUE),
       eaten      = mean(eaten_cum[s], na.rm = TRUE))
}, by = key]

d <- merge(ctrl_s, d, by = key, all.x = TRUE)
d[, dead := is.na(bio_summer) | bio_summer <= thr_alive]
d[, other := loss - eaten]

  out <- d[, .(
    n_art_tiefe = .N,
    share_dead  = mean(dead),
    bio_rel     = sum(bio_summer, na.rm = TRUE) / sum(bio_ctrl),
    loss        = mean(loss,  na.rm = TRUE),     # g m-2, Mittel über Arten je Tiefe
    eaten       = mean(eaten, na.rm = TRUE),
    other       = mean(other, na.rm = TRUE)
  ), by = depth]

  out[, `:=`(MaxGrazing = p$MaxGrazing, HGrazing = p$HGrazing)]
  out
}))

dl <- paste0(sort(unique(abs(res$depth))), " m")
res[, depth_f := factor(paste0(abs(depth), " m"), levels = dl)]
res[, H_f := factor(HGrazing, levels = sort(unique(HGrazing)),
                    labels = paste0("HGrazing = ", sort(unique(HGrazing))))]

# ============================================================================
# 6. TABELLE
# ============================================================================
tab <- copy(res)[, .(depth_m = abs(depth), MaxGrazing, HGrazing, n_art_tiefe,
                     tot_pct       = round(100 * share_dead, 1),
                     biomasse_pct  = round(100 * bio_rel, 1),
                     verlust       = round(loss, 2),
                     gefressen     = round(eaten, 2),
                     sonstige      = round(other, 2))]
setorder(tab, depth_m, HGrazing, MaxGrazing)
print(tab)
fwrite(tab, file.path(out_dir, "tabelle_tiefe_typ3.csv"), sep = ";", dec = ",")

# ============================================================================
# 7. PLOTS
# ============================================================================
theme_set(theme_minimal(base_size = 12) +
            theme(legend.position = "bottom",
                  panel.grid.minor = element_blank(),
                  strip.text = element_text(face = "bold")))

# --- Abbildung 1: Sterben und Biomasse je Tiefe ------------------------------
long <- melt(res, id.vars = c("depth_f", "MaxGrazing", "H_f"),
             measure.vars = c("share_dead", "bio_rel"),
             variable.name = "metric", value.name = "wert")
long[, metric := factor(metric, c("share_dead", "bio_rel"),
                        c("Percentage of species lost",
                          "Summer biomass relative to control"))]

# Auswahl von passenden KIT-Farben als Vektor
kit_colors <- c(
  "#595959", # Schwarz
  "#4664AA", # KIT-Blau
  "#009682", # KIT-Grün (Primärfarbe)
  "#8CB63C" # KIT-Maigruen
)

p1 <- ggplot(long, aes(MaxGrazing, wert, colour = depth_f, shape = depth_f)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2.8) +
  facet_grid(metric ~ H_f) +
  scale_x_continuous(trans = "log2", breaks = sort(unique(res$MaxGrazing))) +
  scale_y_continuous(labels = percent, limits = c(0, 1)) +
  #scale_colour_viridis_d(end = 0.85, name = "Tiefe") +
  scale_colour_manual(
    values = kit_colors, 
    name = "Tiefe"
  )+
  scale_shape_discrete(name = "Tiefe") +
  labs(x = "MaxGrazing [g m-2 d-1] (log2 scale)", y = NULL)

ggsave(file.path(out_dir, "01_tiefe_sterben_biomasse.png"), p1,
       width = 12, height = 6, dpi = 250, bg = "white")

# --- Abbildung 2: Verlust gestapelt, je Tiefe --------------------------------
bar <- melt(res, id.vars = c("depth_f", "MaxGrazing", "H_f"),
            measure.vars = c("eaten", "other"),
            variable.name = "komponente", value.name = "g_m2")
bar[, komponente := factor(komponente, c("other", "eaten"),
                           c("Other losses (balance residual)", "Direct consumption"))]

p2 <- ggplot(bar, aes(factor(MaxGrazing), g_m2, fill = komponente)) +
  geom_col(width = 0.7) +
  geom_hline(yintercept = 0, colour = "grey40", linewidth = 0.3) +
  facet_grid(depth_f ~ H_f, scales = if (free_y) "free_y" else "fixed") +
  scale_fill_manual(values = c("Direct consumption" = "#8cb43c",
                               "Other losses (balance residual)" = "#009a82"),
                    breaks = c("Direct consumption", "Other losses (balance residual)")) +
  labs(x = "MaxGrazing [g m-2 d-1]", y = "Lost biomass [g m-2]", fill = NULL)

ggsave(file.path(out_dir, "02_tiefe_verlust_gefressen_vs_sonstige.png"), p2,
       width = 12, height = 10, dpi = 250, bg = "white")

message("Fertig. Ergebnisse in: ", out_dir)

# ============================================================================
# Fraß Prozentual verteilt
# ============================================================================

min_loss <- 1   # g m-2: darunter ist der Anteil wegen kleinem Nenner nicht aussagekräftig

# Berechne Anteile je Tiefe (unter Berücksichtigung von depth_f in `res`)
shr <- res[, .(depth_f, H_f, MaxGrazing, loss,
               `Direct consumption`            = eaten / loss,
               `Other losses (balance residual)` = other / loss)]

# NA setzen, wenn der Verlust unter dem Schwellenwert liegt
shr[loss < min_loss, c("Direct consumption", "Other losses (balance residual)") := NA_real_]

# Ins Long-Format transformieren
shr_long <- melt(shr, id.vars = c("depth_f", "H_f", "MaxGrazing", "loss"),
                 variable.name = "komponente", value.name = "anteil")

shr_long[, komponente := factor(komponente,
                                c("Other losses (balance residual)", "Direct consumption"))]

# Prozentualer Stacked-Plot mit Tiefen-Facettierung
p_pct <- ggplot(shr_long, aes(factor(MaxGrazing), anteil, fill = komponente)) +
  geom_col(width = 0.7) +
  geom_hline(yintercept = c(0, 1), colour = "grey40", linewidth = 0.3) +
  geom_text(aes(label = percent(anteil, accuracy = 1), colour = komponente),
            position = position_stack(vjust = 0.5), size = 3, na.rm = TRUE) +
  facet_grid(depth_f ~ H_f, scales = if (exists("free_y") && free_y) "free_y" else "fixed") +
  scale_y_continuous(labels = percent, limits = c(0, 1)) +
  scale_fill_manual(values = c("Direct consumption" = "#8cb43c",
                               "Other losses (balance residual)" = "#009a82"),
                    breaks = c("Direct consumption", "Other losses (balance residual)")) +
  scale_colour_manual(values = c("Direct consumption" = "black",
                                 "Other losses (balance residual)" = "white"),
                    guide = "none") +
  labs(x = "MaxGrazing [g m-2 d-1]", y = "Proportion of biomass loss", fill = NULL)

# Speichern der Abbildung
ggsave(file.path(out_dir, "03_tiefe_verlust_anteile_prozent.png"), p_pct,
       width = 12, height = 10, dpi = 250, bg = "white")

message("Prozentualer Tiefen-Verlust-Plot gespeichert in: ", out_dir)

### Einteilung in eutroph/mesotroph/oligotroph je Tiefe
# 1. Kontrolldaten kurz einlesen (falls sie schon gelöscht wurden)
ctrl_temp <- read_full(run_ctrl)

# 2. Maximale Biomasse je Art und Tiefe ermitteln
sp <- ctrl_temp[, .(max_b = max(biomass, na.rm = TRUE)), by = .(speciesID, depth)]
sp[, depth_f := factor(paste0(abs(depth), " m"))]

# 3. Trophiegruppen zuordnen
sp[, grp := fifelse(substr(gsub("\\D", "", speciesID), 1, 2) == "14", "oligotroph",
            fifelse(substr(gsub("\\D", "", speciesID), 1, 2) == "15", "mesotroph", "eutroph"))]

# 4. Aggregieren pro Tiefenstufe und Gruppe
depth_summary <- sp[, .(simuliert = .N, 
                        etabliert = sum(max_b > 1),
                        anteil = round(mean(max_b > 1), 2)), 
                    by = .(depth_f, grp)]

setorder(depth_summary, depth_f, grp)
print(depth_summary)

# Speicher aufräumen
rm(ctrl_temp)

# 1. Nur die 65 gemeinsamen Arten behalten
common <- ctrl_s[, .(nd = uniqueN(depth)), by = speciesID][nd == uniqueN(ctrl_s$depth), speciesID]
ctrl_s <- ctrl_s[speciesID %in% common]

# 2. Trophiegruppen auch für diese gefilterten Arten hinzufügen:
ctrl_s[, grp := fifelse(substr(gsub("\\D", "", speciesID), 1, 2) == "14", "oligotroph",
                fifelse(substr(gsub("\\D", "", speciesID), 1, 2) == "15", "mesotroph", "eutroph"))]

# Zählen, wie viele Arten welcher Trophiegruppe in jeder Tiefe liegen
art_pro_tiefe <- ctrl_s[, .(anzahl_arten = uniqueN(speciesID)), by = .(depth, grp)]

# Schön sortiert ausgeben
setorder(art_pro_tiefe, depth, grp)
print(art_pro_tiefe)