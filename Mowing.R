# ============================================================================
# MOWING vs. CONTROL (Chiemsee)
#
# Verglichen werden:
#   1. Sommerbiomasse (Mittel Jun-Sep): absolut und relativ zur Kontrolle
#   2. Sterben: Sommermittel <= thr_alive [g m-2] (Bestand, NICHT pro Tag)
#   3. Verteilung der relativen Biomasse über Art-Tiefen
# jeweils gesamt und je Tiefenstufe.
#
# Bewertet werden nur Art-Tiefen, die in der Kontrolle leben
# (Sommermittel > thr_alive). Sterben in der Kontrolle ist damit per
# Definition 0 %.
#
# Das Skript immer komplett von oben ausführen.
# ============================================================================
# ============================================================================
# 1. EINSTELLUNGEN
# ============================================================================
wd <- "c:/Users/vajah/Lokale Dokumente/Github/ForschVeg-MGM/master-MGM"


run_ctrl <- "final_chiemsee_425_control"
run_mow  <- "final_chiemsee_425_mowing"

day_from  <- 152   # 1. Juni
day_to    <- 273   # 30. September
thr_alive <- 1.0   # g m-2 (Sommermittel der Biomasse)

out_dir <- file.path(wd, "output_analysis/mowing", "auswertung_mowing")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

key <- c("lakeID", "speciesID", "depth")

# ============================================================================
# 2. EINLESEN: Sommermittel je Art und Tiefe
# ============================================================================
read_summer <- function(run) {
  f <- file.path(wd, "output_analysis/mowing", run, "all_res.rds")
  if (!file.exists(f)) stop("Datei nicht gefunden: ", f)
  x <- readRDS(f)
  setDT(x)

  miss <- setdiff(c(key, "day", "biomass"), names(x))
  if (length(miss) > 0) stop(run, ": Spalten fehlen: ", paste(miss, collapse = ", "))

  x <- x[day >= day_from & day <= day_to, c(key, "day", "biomass"), with = FALSE]
  x[, depth := round(as.numeric(depth), 3)]
  # mehrere Zeilen pro Art/Tiefe/Tag aufsummieren
  x <- x[, .(biomass = sum(biomass, na.rm = TRUE)), by = c(key, "day")]
  x[, .(bio = mean(biomass, na.rm = TRUE)), by = key]
}

message("Lese Kontrolle: ", run_ctrl)
ctrl <- read_summer(run_ctrl)
setnames(ctrl, "bio", "bio_ctrl")

message("Lese Mowing: ", run_mow)
mow <- read_summer(run_mow)
setnames(mow, "bio", "bio_mow")

# ============================================================================
# 3. ZUSAMMENFÜHREN
# ============================================================================
ctrl <- ctrl[!is.na(bio_ctrl) & bio_ctrl > thr_alive]    # nur lebende Art-Tiefen der Kontrolle

d <- merge(ctrl, mow, by = key, all.x = TRUE)
d[is.na(bio_mow), bio_mow := 0]                           # fehlt im Mowing-Lauf = 0
d[, `:=`(rel  = bio_mow / bio_ctrl,
         dead = bio_mow <= thr_alive)]

message("Schwelle: ", thr_alive, " g m-2")
message("Bewertet: ", nrow(d), " Art-Tiefen (", uniqueN(d$speciesID), " Arten)")

# ============================================================================
# 4. ZUSAMMENFASSUNGEN
# ============================================================================
summ <- function(x) x[, .(
  n_art_tiefe   = .N,
  n_dead        = sum(dead),
  share_dead    = mean(dead),
  mean_ctrl     = mean(bio_ctrl),
  mean_mow      = mean(bio_mow),
  rel_biomass   = sum(bio_mow) / sum(bio_ctrl)
)]

by_depth <- d[, summ(.SD), by = depth]
overall  <- summ(d)[, depth := NA_real_]

# Artebene: Art gilt als gestorben, wenn sie an allen Tiefen tot ist
sp <- d[, .(n_tiefen = .N,
            bio_ctrl = sum(bio_ctrl),
            bio_mow  = sum(bio_mow),
            dead     = all(dead)), by = speciesID]
sp[, rel := bio_mow / bio_ctrl]

message("Arten gesamt: ", nrow(sp), "; davon gestorben (an allen Tiefen tot): ",
        sum(sp$dead), " (", round(100 * mean(sp$dead), 1), " %)")

tab <- rbind(by_depth[order(-depth)], overall, fill = TRUE)
tab_out <- copy(tab)
tab_out[, `:=`(depth_m      = abs(depth),
               share_dead_pct = round(100 * share_dead, 1),
               rel_biomass_pct = round(100 * rel_biomass, 1),
               mean_ctrl = round(mean_ctrl, 2),
               mean_mow  = round(mean_mow, 2))]
tab_out <- tab_out[, .(depth_m, n_art_tiefe, n_dead, share_dead_pct,
                       mean_ctrl_g_m2 = mean_ctrl, mean_mow_g_m2 = mean_mow,
                       rel_biomass_pct)]
print(tab_out)

fwrite_de <- function(x, name) fwrite(x, file.path(out_dir, name), sep = ";", dec = ",")
fwrite_de(tab_out, "tabelle_mowing_vs_control.csv")
fwrite_de(sp[order(rel)], "arten_mowing_vs_control.csv")

# ============================================================================
# 5. PLOTS
# ============================================================================
theme_set(theme_minimal(base_size = 12) +
            theme(legend.position = "bottom",
                  panel.grid.minor = element_blank(),
                  panel.grid.major.x = element_blank(),
                  strip.text = element_text(face = "bold")))

# Beschriftung der Tiefenstufen mit Anzahl Art-Tiefen
dl <- tab[!is.na(depth)][order(-depth), paste0(abs(depth), " m\n(n = ", n_art_tiefe, ")")]
lab_of <- function(dep, n) fifelse(is.na(dep), paste0("Overall\n(n = ", n, ")"),
                                   paste0(abs(dep), " m\n(n = ", n, ")"))
tab[, depth_lab := factor(lab_of(depth, n_art_tiefe), levels = c(dl, lab_of(NA_real_, overall$n_art_tiefe)))]

sub_txt <- paste0("Summer mean (day ", day_from, "-", day_to,
                  "); only species-depth combinations alive in the control (> ", thr_alive, " g m-2)")

# --- Abbildung 1: Sommerbiomasse absolut, Kontrolle vs. Mowing --------------
b <- melt(tab, id.vars = c("depth_lab", "rel_biomass"),
          measure.vars = c("mean_ctrl", "mean_mow"),
          variable.name = "scenario", value.name = "bio")
b[, scenario := factor(scenario, c("mean_ctrl", "mean_mow"), c("Control", "Mowing"))]
b[scenario == "Control", rel_biomass := NA_real_]

p1 <- ggplot(b, aes(depth_lab, bio, fill = scenario)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.7) +
  geom_text(aes(label = percent(rel_biomass, accuracy = 1)),
            position = position_dodge(width = 0.75), vjust = -0.4, size = 3.2, na.rm = TRUE) +
  scale_fill_manual(values = c("Control" = "grey65", "Mowing" = "#009a82")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(x = NULL, y = "Mean summer biomass [g m-2]", fill = NULL,
       title = "Summer biomass: mowing vs. control",
       subtitle = paste0(sub_txt, "\nPercentages: mowing relative to control"))

ggsave(file.path(out_dir, "01_sommerbiomasse_mowing_vs_control.png"), p1,
       width = 9, height = 5, dpi = 250, bg = "white")

# --- Abbildung 2: Sterben ---------------------------------------------------
p2 <- ggplot(tab, aes(depth_lab, share_dead)) +
  geom_col(fill = "#e08214", width = 0.6) +
  geom_text(aes(label = paste0(percent(share_dead, accuracy = 0.1), "\n(", n_dead, "/", n_art_tiefe, ")")),
            vjust = -0.3, size = 3.2) +
  scale_y_continuous(labels = percent, limits = c(0, 1), expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = "Share of dead species-depth combinations",
       title = "Mortality under mowing",
       subtitle = paste0("Dead = summer mean <= ", thr_alive,
                         " g m-2 (stock, not per day); control = 0 % by definition"))

ggsave(file.path(out_dir, "02_sterben_mowing.png"), p2,
       width = 8, height = 5, dpi = 250, bg = "white")

# --- Abbildung 3: Verteilung der relativen Biomasse -------------------------
dd <- merge(d, tab[!is.na(depth), .(depth, depth_lab)], by = "depth")

p3 <- ggplot(dd, aes(depth_lab, rel)) +
  geom_hline(yintercept = 1, colour = "grey40", linewidth = 0.4, linetype = "dashed") +
  geom_jitter(width = 0.18, alpha = 0.25, size = 0.9, colour = "#009a82") +
  geom_boxplot(width = 0.5, outlier.shape = NA, fill = NA, colour = "black") +
  scale_y_continuous(labels = percent) +
  labs(x = NULL, y = "Summer biomass relative to control",
       title = "Species-level response to mowing",
       subtitle = paste0(sub_txt, "\nDashed line = no change; each point is one species at one depth"))

ggsave(file.path(out_dir, "03_verteilung_relative_biomasse.png"), p3,
       width = 8, height = 5, dpi = 250, bg = "white")

message("Fertig. Ergebnisse in: ", out_dir)

# --- Variante 1: Punkte, getrennt nach Verlust / unverändert / Zuwachs -------
tol    <- 0.05    # Verlust erst ab 5 %, damit Rundungsrauschen nicht zählt
tol_up <- 0.001   # Zuwachs erst ab 100,1 %, damit Rundungsrauschen nicht zählt

lab_loss <- paste0("Loss > ", 100 * tol, " %")
lab_gain <- "More than control (> 100 %)"
lab_same <- paste0("Unchanged (loss < ", 100 * tol, " %)")

dd[, resp := factor(fifelse(rel < 1 - tol, lab_loss,
                    fifelse(rel > 1 + tol_up, lab_gain, lab_same)),
                    levels = c(lab_same, lab_loss, lab_gain))]
setorder(dd, resp)   # Zuwächse und Verluste werden über den grauen Punkten gezeichnet

aff <- dd[, .(n = .N,
              n_aff = sum(rel < 1 - tol),
              n_up  = sum(rel > 1 + tol_up)), by = depth_lab]
aff[, share_aff := n_aff / n]
y_top <- max(1.1, max(dd$rel, na.rm = TRUE)) + 0.05

p3a <- ggplot(dd, aes(depth_lab, rel)) +
  geom_hline(yintercept = 1, colour = "grey40", linewidth = 0.4, linetype = "dashed") +
  geom_point(aes(colour = resp),
             position = position_jitter(width = 0.2, height = 0, seed = 1),
             alpha = 0.6, size = 1.3) +
  geom_text(data = aff, inherit.aes = FALSE,
            aes(x = depth_lab, y = y_top,
                label = paste0(n_aff, " of ", n, " affected\n", n_up, " increased")),
            size = 3.4) +
  scale_colour_manual(values = setNames(c("#8B8B8B", "#009682", "#A3107C"),
                                        c(lab_same, lab_loss, lab_gain)),
                      name = NULL) +
  scale_y_continuous(labels = percent, expand = expansion(mult = c(0.02, 0.1))) +
  guides(colour = guide_legend(override.aes = list(alpha = 1, size = 2.5))) +
  labs(x = NULL, y = "Summer biomass relative to control")
       #subtitle = paste0(sub_txt, "\nGreen = more than ", 100 * tol,
       #                  " % biomass loss; dashed line = no change; violet = more than control (> 100 %)"))

ggsave(file.path(out_dir, "03a_reaktion_punkte.png"), p3a,
       width = 8, height = 5, dpi = 250, bg = "white")

# Variante 2: Anteil betroffener Art-Tiefen, gestapelt nach Stärke des Verlusts
dd[, loss_class := cut(1 - rel, breaks = c(-Inf, tol, 0.25, 0.5, Inf), right = FALSE,
                       labels = c("unchanged", "5-25 %", "25-50 %", ">50 %"))]
sev <- dd[loss_class != "unchanged", .N, by = .(depth_lab, loss_class)]
sev <- merge(sev, aff[, .(depth_lab, n)], by = "depth_lab")
sev[, share := N / n]
sev[, loss_class := factor(loss_class, c("5-25 %", "25-50 %", ">50 %"))]

lvls <- setdiff(levels(dd$depth_lab), grep("^Overall", levels(dd$depth_lab), value = TRUE))

p3b <- ggplot(sev, aes(depth_lab, share, fill = loss_class)) +
  geom_col(width = 0.6) +
  geom_text(data = aff[depth_lab %in% lvls], inherit.aes = FALSE,
            aes(x = depth_lab, y = share_aff,
                label = paste0(percent(share_aff, accuracy = 1), "\n(", n_aff, "/", n, ")")),
            vjust = -0.3, size = 3.3) +
  scale_fill_manual(values = c("5-25 %" = "#8CB63C", "25-50 %" = "#009682", ">50 %" = "#595959"),
                    name = "Biomass loss vs. control") +
  scale_x_discrete(limits = lvls, drop = FALSE) +
  scale_y_continuous(labels = percent, expand = expansion(mult = c(0, 0.15))) +
  labs(x = NULL, y = "Share of affected species-depth combinations")

ggsave(file.path(out_dir, "03b_reaktion_anteile.png"), p3b,
       width = 8, height = 5, dpi = 250, bg = "white")

message("Fertig. Ergebnisse in: ", out_dir)

# ============================================================================
# ARTEN: Zuwachs über 100 % und Sterben, mit Artnummer
# ============================================================================
tol_up <- 0.001   # "über 100 %" erst ab 100,1 %, damit Rundungsrauschen nicht zählt

d[, species_nr := as.integer(gsub("\\D", "", as.character(speciesID)))]
d[, trophie := fcase(species_nr %/% 1000L == 14L, "oligotroph",
                     species_nr %/% 1000L == 15L, "mesotroph",
                     species_nr %/% 1000L == 16L, "eutroph",
                     default = "andere")]

# Info je Art: in wie vielen Tiefen lebt sie in der Kontrolle, stirbt sie an allen Tiefen?
sp_info <- sp[, .(speciesID, n_tiefen_kontrolle = n_tiefen, tot_an_allen_tiefen = dead)]

fmt_sp <- function(x) {
  x <- merge(x, sp_info, by = "speciesID", all.x = TRUE)
  x[, .(tiefe_m = abs(depth), species_nr, trophie,
        bio_ctrl = round(bio_ctrl, 2), bio_mow = round(bio_mow, 2),
        rel_pct = round(100 * rel, 1),
        n_tiefen_kontrolle, tot_an_allen_tiefen)]
}

# 1) Arten mit mehr Biomasse als in der Kontrolle (1,5 m und 3 m)
up <- fmt_sp(d[rel > 1 + tol_up & abs(depth) %in% c(1.5, 3)])[order(tiefe_m, -rel_pct)]

# 2) Arten, die bei 1,5 m sterben (Sommermittel <= Schwelle)
dead15 <- fmt_sp(d[dead == TRUE & abs(depth) == 1.5])[order(rel_pct)]

cat("\n=== Mehr Biomasse als Kontrolle ===\n")
print(up)
cat("\n=== Sterben bei 1,5 m ===\n")
print(dead15)

# Nur die Nummern zum Kopieren
cat("\nArtnummern 'Zuwachs' 1,5 m:", up[tiefe_m == 1.5, species_nr], "\n")
cat("Artnummern 'Zuwachs' 3 m:  ", up[tiefe_m == 3,   species_nr], "\n")
cat("Artnummern 'Sterben' 1,5 m:", dead15$species_nr, "\n")

fwrite_de(up,     "arten_zuwachs_ueber_100.csv")
fwrite_de(dead15, "arten_sterben_1.5m.csv")