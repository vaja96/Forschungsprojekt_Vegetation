# ============================================================================
# VERGLEICH HOLLING TYP II vs. TYP III (Chiemsee) - schlanke Auswertung, v2
#
# Abbildung 1: Anteil gestorbener Arten und relative Sommerbiomasse
# Abbildung 2: Verlorene Biomasse [g m-2], aufgeteilt in
#                - direkt gefressen
#                - sonstige Verluste (Bilanzrest, indirekte Effekte)
#
# Bilanz (pro Art-Tiefe, am Tag des Kontrollmaximums):
#   Verlust       = Biomasse_Kontrolle(Peak) - Biomasse_Szenario(Peak)
#   gefressen     = kumulierter Fraß vom Jahresanfang bis zum Peak-Tag
#   sonstige      = Verlust - gefressen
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
g_use <- c(1, 2, 4, 8, 16)      # MaxGrazing
H_use <- c(50, 100, 200)             # HGrazing
p_use <- 2                  # PGrazing (nur Typ III)

# --- Definitionen ------------------------------------------------------------
day_from  <- 152            # 1. Juni
day_to    <- 273            # 30. September
thr_alive <- 1            # g m-2: Sommermittel <= Schwelle gilt als tot

# mögliche Namen der Fraß-Spalte (erste passende wird genommen)
herb_candidates <- c("herbivory", "consumed", "consumed_herb", "grazing")

out_dir <- file.path(wd, "output_analysis/comparison_typ_2_3", "auswertung_typ2_vs_typ3")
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
# 3. SZENARIEN FINDEN
# ============================================================================
runs <- list.dirs(file.path(wd, "output"), full.names = FALSE, recursive = FALSE)
pat  <- paste0("^", prefix, "_t([23])_g([0-9.]+)_H([0-9.]+)(_p([0-9.]+))?$")
m    <- regmatches(runs, regexec(pat, runs))
ok   <- which(lengths(m) > 0)

scen <- rbindlist(lapply(ok, function(i) {
  x <- m[[i]]
  data.table(run = runs[i], type = as.integer(x[2]),
             MaxGrazing = as.numeric(x[3]), HGrazing = as.numeric(x[4]),
             PGrazing = suppressWarnings(as.numeric(x[6])))
}))

scen <- scen[MaxGrazing %in% g_use & HGrazing %in% H_use &
               (type == 2 | (type == 3 & PGrazing %in% p_use))]
scen <- scen[file.exists(file.path(wd, "output", run, "all_res.rds"))]
setorder(scen, type, HGrazing, MaxGrazing)

erwartet <- length(g_use) * length(H_use) * 2
message("Gefundene Szenarien: ", nrow(scen), " (erwartet: ", erwartet, ")")
if (nrow(scen) < erwartet) {
  fehlt <- fsetdiff(
    CJ(type = c(2L, 3L), MaxGrazing = g_use, HGrazing = H_use),
    scen[, .(type, MaxGrazing, HGrazing)])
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
ctrl_d <- ctrl[, .(lakeID, speciesID, depth, day, biomass_ctrl = biomass)]
rm(ctrl); gc()
message("Bewertet werden ", nrow(ctrl_s), " Art-Tiefe-Kombinationen (",
        uniqueN(ctrl_s$speciesID), " Arten)")

# ============================================================================
# 5. SZENARIEN AUSWERTEN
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

  sp <- d[, .(dead = all(dead)), by = speciesID]   # Art tot = an allen Tiefen tot

  data.table(
    type = p$type, MaxGrazing = p$MaxGrazing, HGrazing = p$HGrazing,
    share_dead = mean(sp$dead),
    bio_rel    = sum(d$bio_summer, na.rm = TRUE) / sum(d$bio_ctrl),
    loss       = mean(d$loss,  na.rm = TRUE),    # g m-2, Mittel über Art-Tiefen
    eaten      = mean(d$eaten, na.rm = TRUE),
    other      = mean(d$other, na.rm = TRUE)
  )
}))

res[, type_f := factor(type, c(2, 3), c("Typ II", paste0("Typ III (p = ", p_use[1], ")")))]
res[, H_f := factor(HGrazing, levels = sort(unique(HGrazing)),
                    labels = paste0("HGrazing = ", sort(unique(HGrazing))))]

# ============================================================================
# 6. TABELLE
# ============================================================================
tab <- dcast(res, MaxGrazing + HGrazing ~ type,
             value.var = c("share_dead", "bio_rel", "loss", "eaten", "other"))
tab <- tab[, .(MaxGrazing, HGrazing,
               tot_Typ2_pct      = round(100 * share_dead_2, 1),
               tot_Typ3_pct      = round(100 * share_dead_3, 1),
               biomasse_Typ2_pct = round(100 * bio_rel_2, 1),
               biomasse_Typ3_pct = round(100 * bio_rel_3, 1),
               verlust_Typ2      = round(loss_2, 2),
               gefressen_Typ2    = round(eaten_2, 2),
               sonstige_Typ2     = round(other_2, 2),
               verlust_Typ3      = round(loss_3, 2),
               gefressen_Typ3    = round(eaten_3, 2),
               sonstige_Typ3     = round(other_3, 2))]
setorder(tab, HGrazing, MaxGrazing)
print(tab)
fwrite(tab, file.path(out_dir, "tabelle_typ2_vs_typ3.csv"), sep = ";", dec = ",")

# ============================================================================
# 7. PLOTS
# ============================================================================
theme_set(theme_minimal(base_size = 12) +
            theme(legend.position = "bottom",
                  panel.grid.minor = element_blank(),
                  strip.text = element_text(face = "bold")))

cols <- setNames(c("#8CB63C", "#009682"), levels(res$type_f))
w_fig <- 3.5 + 3 * length(H_use)

# --- Abbildung 1: Sterben und Biomasse --------------------------------------
long <- melt(res, id.vars = c("type_f", "MaxGrazing", "H_f"),
             measure.vars = c("share_dead", "bio_rel"),
             variable.name = "metric", value.name = "wert")
long[, metric := factor(metric, c("share_dead", "bio_rel"),
                        c("Percentage of species lost",
                          "Summer biomass relative to control"))]

p1 <- ggplot(long, aes(MaxGrazing, wert, colour = type_f, shape = type_f)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 3) +
  facet_grid(metric ~ H_f) +
  scale_x_continuous(trans = "log2", breaks = sort(unique(res$MaxGrazing))) +
  scale_y_continuous(labels = percent, limits = c(0, 1)) +
  scale_colour_manual(values = cols) +
  labs(x = "MaxGrazing [g m-2 d-1] (log2 scale)", y = NULL, colour = NULL, shape = NULL,
       )

ggsave(file.path(out_dir, "01_typ2_vs_typ3.png"), p1,
       width = w_fig, height = 6, dpi = 250, bg = "white")

# --- Abbildung 2: verlorene Biomasse, gestapelt -----------------------------
bar <- melt(res, id.vars = c("type_f", "MaxGrazing", "H_f"),
            measure.vars = c("eaten", "other"),
            variable.name = "komponente", value.name = "g_m2")
bar[, komponente := factor(komponente, c("other", "eaten"),
                           c("Other losses (balance residual)", "Direct consumption"))]

p2 <- ggplot(bar, aes(factor(MaxGrazing), g_m2, fill = komponente)) +
  geom_col(width = 0.7) +
  geom_hline(yintercept = 0, colour = "grey40", linewidth = 0.3) +
  facet_grid(H_f ~ type_f) +
  scale_fill_manual(values = c("Direct consumption" = "#8CB63C",
                               "Other losses (balance residual)" = "#009682"),
                    breaks = c("Direct consumption", "Other losses (balance residual)")) +
  labs(x = "MaxGrazing [g m-2 d-1]", y = "Lost biomass [g m-2]", fill = NULL,
      )

ggsave(file.path(out_dir, "02_verlust_gefressen_vs_sonstige.png"), p2,
       width = 9, height = 2.8 + 2.2 * length(H_use), dpi = 250, bg = "white")

message("Fertig. Ergebnisse in: ", out_dir)

# ============================================================================
# 8. TAG DES BIOMASSEMAXIMUMS PRO ART (Summe über alle Tiefen)
# ============================================================================
peak_day <- function(run) {
  x <- read_full(run, need_herb = FALSE)
  x <- x[speciesID %in% unique(ctrl_s$speciesID)]      # nur Arten, die in der Kontrolle leben
  x <- x[, .(biomass = sum(biomass, na.rm = TRUE)), by = .(speciesID, day)]
  x[, .(peak_day = day[which.max(biomass)],
        peak_bio = max(biomass, na.rm = TRUE)), by = speciesID]
}

pk_ctrl <- peak_day(run_ctrl)
setnames(pk_ctrl, c("peak_day", "peak_bio"), c("peak_day_ctrl", "peak_bio_ctrl"))

pk <- rbindlist(lapply(seq_len(nrow(scen)), function(i) {
  r <- peak_day(scen$run[i])
  r[, `:=`(type = scen$type[i], MaxGrazing = scen$MaxGrazing[i],
           HGrazing = scen$HGrazing[i])]
}))

pk <- merge(pk, pk_ctrl, by = "speciesID")

# bei (fast) toten Arten ist das Maximum bedeutungslos -> NA
pk[peak_bio <= thr_alive, peak_day := NA_integer_]
pk[, shift_days := peak_day - peak_day_ctrl]       # positiv = Maximum später als in der Kontrolle
setorder(pk, type, HGrazing, MaxGrazing, speciesID)

fwrite(pk, file.path(out_dir, "biomassemaximum_tag_pro_art.csv"), sep = ";", dec = ",")

# Kurzüberblick: Median über alle Arten je Szenario
print(pk[, .(
  n_arten_lebend = sum(!is.na(peak_day)),
  
  tag_median = if (all(is.na(peak_day))) {
    NA_real_
  } else {
    as.numeric(median(peak_day, na.rm = TRUE))
  },
  
  tag_ctrl_median = if (all(is.na(peak_day_ctrl))) {
    NA_real_
  } else {
    as.numeric(median(peak_day_ctrl, na.rm = TRUE))
  },
  
  verschiebung_median = if (all(is.na(shift_days))) {
    NA_real_
  } else {
    as.numeric(median(shift_days, na.rm = TRUE))
  }
), by = .(type, MaxGrazing, HGrazing)])


# ============================================================================
# 8. TAG DES BIOMASSEMAXIMUMS PRO ART (Summe über alle Tiefen)
# ============================================================================
peak_day <- function(run) {
  x <- read_full(run, need_herb = FALSE)
  x <- x[speciesID %in% unique(ctrl_s$speciesID)]      # nur Arten, die in der Kontrolle leben
  x <- x[, .(biomass = sum(biomass, na.rm = TRUE)), by = .(speciesID, day)]
  x[, .(peak_day = day[which.max(biomass)],
        peak_bio = max(biomass, na.rm = TRUE)), by = speciesID]
}

pk_ctrl <- peak_day(run_ctrl)
setnames(pk_ctrl, c("peak_day", "peak_bio"), c("peak_day_ctrl", "peak_bio_ctrl"))

pk <- rbindlist(lapply(seq_len(nrow(scen)), function(i) {
  r <- peak_day(scen$run[i])
  r[, `:=`(type = scen$type[i], MaxGrazing = scen$MaxGrazing[i],
           HGrazing = scen$HGrazing[i])]
}))

pk <- merge(pk, pk_ctrl, by = "speciesID")

# bei (fast) toten Arten ist das Maximum bedeutungslos -> NA
pk[peak_bio <= thr_alive, peak_day := NA_integer_]
pk[, shift_days := peak_day - peak_day_ctrl]       # positiv = Maximum später als in der Kontrolle
setorder(pk, type, HGrazing, MaxGrazing, speciesID)

fwrite(pk, file.path(out_dir, "biomassemaximum_tag_pro_art.csv"), sep = ";", dec = ",")

# Kurzüberblick: Median über alle Arten je Szenario
print(pk[, .(n_arten_lebend      = sum(!is.na(peak_day)),
             tag_median          = as.numeric(median(peak_day, na.rm = TRUE)),
             tag_ctrl_median     = as.numeric(median(peak_day_ctrl)),
             verschiebung_median = as.numeric(median(shift_days, na.rm = TRUE))),
         by = .(type, MaxGrazing, HGrazing)])

# ============================================================================
# 9. MITTLERER SHIFT DES BIOMASSEPEAKS
# ============================================================================
# shift_days = Tag Peak mit Herbivorie - Tag Peak Kontrolle
# positiv in forward_days = Peak nach vorne gezogen
pk[, forward_days := as.numeric(-shift_days)]

shift_sum <- pk[!is.na(peak_day), .(
  n_arten         = .N,
  shift_mean_tage = round(mean(forward_days), 1),
  shift_sd        = round(sd(forward_days), 1),
  shift_median    = as.numeric(median(forward_days)),
  anteil_frueher  = round(mean(forward_days > 0), 2)
), by = .(type, MaxGrazing, HGrazing)]

setorder(shift_sum, type, HGrazing, MaxGrazing)
print(shift_sum)
fwrite(shift_sum, file.path(out_dir, "peak_shift_mittel.csv"), sep = ";", dec = ",")

shift_sum[, type_f := factor(type, c(2, 3), levels(res$type_f))]
shift_sum[, H_f := factor(HGrazing, levels = sort(unique(HGrazing)),
                          labels = paste0("HGrazing = ", sort(unique(HGrazing))))]

p3 <- ggplot(shift_sum, aes(MaxGrazing, shift_mean_tage, colour = type_f, shape = type_f)) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 3) +
  facet_wrap(~H_f, nrow = 1) +
  scale_x_continuous(trans = "log2", breaks = sort(unique(shift_sum$MaxGrazing))) +
  scale_colour_manual(values = cols) +
  labs(x = "MaxGrazing (log2-Skala)",
       y = "Peak nach vorne gezogen [Tage]",
       colour = NULL, shape = NULL,
       title = "Verschiebung des Biomassepeaks durch Herbivorie",
       subtitle = "Mittel über überlebende Arten; positiv = Peak früher als in der Kontrolle")

ggsave(file.path(out_dir, "03_peak_shift.png"), p3,
       width = 3.5 + 3 * length(H_use), height = 4, dpi = 250, bg = "white")

# Gesamtmittel über alle Szenarien und alle überlebenden Arten
pk[!is.na(peak_day), round(mean(forward_days), 1)]

# je Funktionstyp
pk[!is.na(peak_day), .(shift_mean_tage = round(mean(forward_days), 1),
                       shift_median    = as.numeric(median(forward_days)),
                       n               = .N), by = type]

x  <- read_full(run_ctrl)
sm <- x[day >= day_from & day <= day_to, .(b = mean(biomass)), by = key]
sp <- sm[, .(max_b = max(b)), by = speciesID]   # bester Tiefenhorizont je Art

c(simuliert = nrow(sp),
  ueber_1   = sum(sp$max_b > 1),     # sollte 349 sein
  ueber_0.1 = sum(sp$max_b > 0.1),
  ueber_0   = sum(sp$max_b > 0))

sp[, grp := fifelse(substr(gsub("\\D", "", speciesID), 1, 2) == "14", "oligotroph",
            fifelse(substr(gsub("\\D", "", speciesID), 1, 2) == "15", "mesotroph", "eutroph"))]
sp[, .(simuliert = .N, etabliert = sum(max_b > 1),
       anteil = round(mean(max_b > 1), 2)), by = grp]

nrow(pk_ctrl)                      # Arten in der Kontrolle (sollte 349 sein)
pk[, uniqueN(speciesID)]           # Arten insgesamt in der Peak-Tabelle (ebenfalls 349)

# ============================================================================
# 10. Fraß Prozentual verteilt
# ============================================================================


min_loss <- 1   # g m-2: darunter ist der Anteil wegen kleinem Nenner nicht aussagekräftig

shr <- res[, .(type_f, H_f, MaxGrazing, loss,
               `Direct consumption`                = eaten / loss,
               `Other losses (balance residual)`   = other / loss)]
shr[loss < min_loss, c("Direct consumption", "Other losses (balance residual)") := NA_real_]

shr_long <- melt(shr, id.vars = c("type_f", "H_f", "MaxGrazing", "loss"),
                 variable.name = "komponente", value.name = "anteil")
shr_long[, komponente := factor(komponente,
                                c("Other losses (balance residual)", "Direct consumption"))]

p_pct <- ggplot(shr_long, aes(factor(MaxGrazing), anteil, fill = komponente)) +
  geom_col(width = 0.7) +
  geom_hline(yintercept = c(0, 1), colour = "grey40", linewidth = 0.3) +
  geom_text(aes(label = percent(anteil, accuracy = 1), colour = komponente),
            position = position_stack(vjust = 0.5), size = 3, na.rm = TRUE) +
  facet_grid(H_f ~ type_f) +
  scale_y_continuous(labels = percent) +
  scale_fill_manual(values = c("Direct consumption" = "#8cb43c",
                               "Other losses (balance residual)" = "#009a82"),
                    breaks = c("Direct consumption", "Other losses (balance residual)")) +
  scale_colour_manual(values = c("Direct consumption" = "black",
                                 "Other losses (balance residual)" = "white"),
                      guide = "none") +
  labs(x = "MaxGrazing [g m-2 d-1]", y = "Proportion of biomass loss", fill = NULL)

ggsave(file.path(out_dir, "03_verlust_anteile_prozent.png"), p_pct,
       width = 9, height = 2.8 + 2.2 * length(H_use), dpi = 250, bg = "white")