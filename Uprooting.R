# ============================================================================
# UPROOTING - SCHLANKE VERLUSTBILANZ (Chiemsee)
#
# Nur Typ III, MaxGrazing = 2, HGrazing = 100, p = 2 (unten einstellbar).
#
# Bilanz (pro Art-Tiefe, Mittel über die Sommertage Jun-Sep):
#   Verlust   = Biomasse_Kontrolle - Biomasse_Szenario
#   gefressen = kumulierter Fraß seit Jahresbeginn
#   ausgerissen = kumuliertes Uprooting seit Jahresbeginn
#   Rest      = Verlust - gefressen - ausgerissen  (Bilanzrest, indirekte Effekte)
#
# Abbildungen:
#   01 absolut [g m-2], gesamt
#   02 Anteile [%], gesamt
#   03 absolut [g m-2], je Tiefe
#   04 Anteile [%], je Tiefe
#
# Das Skript immer komplett von oben ausführen.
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

# --- Auswahl (Typ III) -------------------------------------------------------
g_use <- 2        # MaxGrazing
H_use <- 100      # HGrazing
p_use <- 2        # PGrazing

# --- Definitionen ------------------------------------------------------------
day_from  <- 152  # 1. Juni
day_to    <- 273  # 30. September
thr_alive <- 1.0  # g m-2: nur Art-Tiefen, die in der Kontrolle über der Schwelle leben

min_loss  <- 1    # g m-2: Prozentdarstellung nur, wenn der Verlust größer ist
min_label <- 0.02 # Prozent-Beschriftung erst ab 2 % Anteil (0 = alles beschriften)

herb_candidates <- c("herbivory", "consumed", "consumed_herb", "grazing")

out_dir <- file.path(wd, "output_analysis/uprooting", "auswertung_uprooting_2s")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

key <- c("lakeID", "speciesID", "depth")

# ============================================================================
# 2. EINLESEN
# ============================================================================
read_full <- function(run, flows = TRUE, need_upr = FALSE) {
  f <- file.path(wd, "output", run, "all_res.rds")
  if (!file.exists(f)) stop("Datei nicht gefunden: ", f)
  x <- readRDS(f)
  setDT(x)

  miss <- setdiff(c(key, "day", "biomass"), names(x))
  if (length(miss) > 0) stop(run, ": Spalten fehlen: ", paste(miss, collapse = ", "))

  x[, depth := round(as.numeric(depth), 3)]

  hv <- 0
  uv <- 0
  if (flows) {
    hc <- intersect(herb_candidates, names(x))
    if (length(hc) == 0) {
      stop(run, ": keine Fraß-Spalte gefunden. Vorhanden: ", paste(names(x), collapse = ", "))
    }
    hv <- x[[hc[1]]]

    uc <- grep("uproot", names(x), ignore.case = TRUE, value = TRUE)
    uc <- uc[!grepl("rate|kd|increase", uc, ignore.case = TRUE)]
    if (length(uc) > 0) {
      uv <- x[[uc[1]]]
    } else if (need_upr) {
      stop(run, ": keine Uprooting-Spalte gefunden. Vorhanden: ", paste(names(x), collapse = ", "))
    }
  }
  x[, `:=`(herbivory = hv, uprooting = uv)]
  x[is.na(herbivory), herbivory := 0]
  x[is.na(uprooting), uprooting := 0]

  # mehrere Zeilen pro Art/Tiefe/Tag aufsummieren
  x[, .(biomass   = sum(biomass,   na.rm = TRUE),
        herbivory = sum(herbivory, na.rm = TRUE),
        uprooting = sum(uprooting, na.rm = TRUE)),
    by = c(key, "day")]
}

# ============================================================================
# 3. SZENARIEN FINDEN
# ============================================================================
all_runs <- list.dirs(file.path(wd, "output"), full.names = FALSE, recursive = FALSE)
all_runs <- all_runs[file.exists(file.path(wd, "output", all_runs, "all_res.rds"))]

num <- "[0-9.eE+-]+"
pat <- paste0("^", prefix, "_t3_g(", num, ")_H(", num, ")_p(", num, ")_u(", num, ")_k(", num, ")$")
m   <- regmatches(all_runs, regexec(pat, all_runs))
ok  <- which(lengths(m) > 0)
if (length(ok) == 0) stop("Keine Typ-III-Uprooting-Läufe gefunden. Beispiel: ",
                          prefix, "_t3_g2_H100_p2_u0.0001_k0")

scen <- rbindlist(lapply(ok, function(i) {
  x <- m[[i]]
  data.table(run = all_runs[i], MaxGrazing = as.numeric(x[2]), HGrazing = as.numeric(x[3]),
             PGrazing = as.numeric(x[4]), UprootRate = as.numeric(x[5]),
             UprootKdIncrease = as.numeric(x[6]), kind = "Uprooting")
}))
scen <- scen[MaxGrazing %in% g_use & HGrazing %in% H_use & PGrazing %in% p_use]
if (nrow(scen) == 0) stop("Keine Läufe mit der gewählten Kombination gefunden.")

# Basislauf (nur Herbivorie, ohne Uprooting)
base_run <- paste0(prefix, "_t3_g", g_use, "_H", H_use, "_p", p_use)
if (base_run %in% all_runs) {
  scen <- rbind(scen, data.table(run = base_run, MaxGrazing = g_use, HGrazing = H_use,
                                 PGrazing = p_use, UprootRate = 0, UprootKdIncrease = 0,
                                 kind = "Basis"), fill = TRUE)
} else {
  warning("Basislauf nicht gefunden: ", base_run, " (wird ohne Basis-Balken dargestellt)")
}

u_levels <- sort(unique(scen[kind == "Uprooting", UprootRate]))
k_levels <- sort(unique(scen[kind == "Uprooting", UprootKdIncrease]))

message("Läufe: ", sum(scen$kind == "Uprooting"), " Uprooting + ", sum(scen$kind == "Basis"), " Basis")
message("UprootRate: ", paste(u_levels, collapse = ", "))
message("UprootKdIncrease: ", paste(k_levels, collapse = ", "))

# ============================================================================
# 4. KONTROLLE
# ============================================================================
message("Lese Kontrolle: ", run_ctrl)
ctrl   <- read_full(run_ctrl, flows = FALSE)
ctrl_d <- ctrl[, .(lakeID, speciesID, depth, day, biomass_ctrl = biomass)]
ctrl_s <- ctrl[, .(bio_ctrl = mean(biomass[day >= day_from & day <= day_to], na.rm = TRUE)),
               by = key]
ctrl_s <- ctrl_s[!is.na(bio_ctrl) & bio_ctrl > thr_alive]
rm(ctrl); gc()

dep_n <- ctrl_s[, .(n = .N), by = depth]
message("Schwelle ", thr_alive, " g m-2: ", nrow(ctrl_s), " Art-Tiefen in der Kontrolle")
print(dep_n[order(-depth)])

# ============================================================================
# 5. AUSWERTUNG PRO LAUF
# ============================================================================
analyse <- function(i) {
  p <- scen[i]
  message("[", i, "/", nrow(scen), "] ", p$run)

  x <- read_full(p$run, flows = TRUE, need_upr = (p$kind == "Uprooting"))
  x <- merge(x, ctrl_d, by = c(key, "day"))
  x <- merge(x, ctrl_s[, ..key], by = key)          # nur Referenz-Art-Tiefen
  setorderv(x, c(key, "day"))
  x[, `:=`(herb_cum = cumsum(pmax(herbivory, 0)),
           upr_cum  = cumsum(pmax(uprooting, 0))), by = key]

  d <- x[, {
    s <- day >= day_from & day <= day_to
    list(loss     = mean((biomass_ctrl - biomass)[s], na.rm = TRUE),
         eaten    = mean(herb_cum[s], na.rm = TRUE),
         uprooted = mean(upr_cum[s],  na.rm = TRUE),
         bio_scen = mean(biomass[s],  na.rm = TRUE))   # für Prozentzahl der gestorbenen Arten
  }, by = key]

  d[, rest := loss - eaten - uprooted]
  d[, `:=`(run = p$run, kind = p$kind,
           UprootRate = p$UprootRate, UprootKdIncrease = p$UprootKdIncrease)]
  d
}

all_d <- rbindlist(lapply(seq_len(nrow(scen)), analyse))

sc_by <- c("run", "kind", "UprootRate", "UprootKdIncrease")
agg <- function(by) all_d[, .(n_art_tiefe = .N,
                              loss     = mean(loss,     na.rm = TRUE),
                              eaten    = mean(eaten,    na.rm = TRUE),
                              uprooted = mean(uprooted, na.rm = TRUE),
                              rest     = mean(rest,     na.rm = TRUE)), by = by]
tot   <- agg(sc_by)
tot_d <- agg(c(sc_by, "depth"))

# ============================================================================
# 6. TABELLEN
# ============================================================================
fwrite_de <- function(x, name) fwrite(x, file.path(out_dir, name), sep = ";", dec = ",")

fmt <- function(dt) {
  d <- copy(dt)
  d[, `:=`(share_eaten    = round(100 * eaten / loss, 1),
           share_uprooted = round(100 * uprooted / loss, 1),
           share_rest     = round(100 * rest / loss, 1))]
  num_cols <- c("loss", "eaten", "uprooted", "rest")
  d[, (num_cols) := lapply(.SD, round, 2), .SDcols = num_cols]
  d
}
print(fmt(tot)[order(kind, UprootKdIncrease, UprootRate)])
fwrite_de(fmt(tot),   "verlustbilanz_gesamt.csv")
fwrite_de(fmt(tot_d), "verlustbilanz_je_tiefe.csv")

# ============================================================================
# 7. PLOTDATEN
# ============================================================================
# Basis (nur Herbivorie) wird in jedes Kd-Panel kopiert, damit sie überall als Referenz steht
prep <- function(dt) {
  b <- dt[kind == "Basis"]
  u <- dt[kind == "Uprooting"]
  b_rep <- rbindlist(lapply(k_levels, function(k) {
    z <- copy(b)
    z[, UprootKdIncrease := k]
    z
  }))
  out <- rbind(u, b_rep, fill = TRUE)
  out[, u_f := factor(fifelse(kind == "Basis", "Basis", as.character(UprootRate)),
                      levels = c("Basis", as.character(u_levels)))]
  out[, k_f := factor(UprootKdIncrease, levels = k_levels,
                    labels = paste0("Kd-Increase = ", k_levels, " m\u207B\u00B9"))] 
}

pd   <- prep(tot)
pd_d <- prep(tot_d)

dl <- dep_n[order(-depth), paste0(abs(depth), " m (n = ", n, ")")]
pd_d[, depth_f := factor(paste0(abs(depth), " m (n = ", dep_n$n[match(depth, dep_n$depth)], ")"),
                         levels = dl)]

comp_levels <- c("Other losses (balance residual)", "Uprooting", "Direct consumption")

to_long <- function(dt, ids) {
  l <- melt(dt, id.vars = ids, measure.vars = c("eaten", "uprooted", "rest"),
            variable.name = "comp", value.name = "val")
  l[, comp := factor(comp, c("rest", "uprooted", "eaten"), comp_levels)]
  l
}

to_pct <- function(dt) {
  d <- copy(dt)
  cols <- c("eaten", "uprooted", "rest")
  d[, (cols) := lapply(.SD, function(v) fifelse(loss >= min_loss, v / loss, NA_real_)),
    .SDcols = cols]
  d
}

# ============================================================================
# 8. PLOTS
# ============================================================================
theme_set(theme_minimal(base_size = 12) +
            theme(legend.position = "bottom",
                  panel.grid.minor = element_blank(),
                  strip.text = element_text(face = "bold")))

fills     <- c("Direct consumption" = "#8CB63C", "Uprooting" = "#A7822E",
               "Other losses (balance residual)" = "#009682")
text_cols <- c("Direct consumption" = "black", "Uprooting" = "black",
               "Other losses (balance residual)" = "white")

#sub_base <- paste0("Type III, MaxGrazing = ", g_use, ", HGrazing = ", H_use, ", p = ", p_use,
 #                  "; mean over summer days (Jun-Sep) relative to control")

bar_plot <- function(l, facet, title, pct = FALSE) {
  g <- ggplot(l, aes(u_f, val, fill = comp)) +
    geom_col(width = 0.7) +
    geom_hline(yintercept = 0, colour = "grey40", linewidth = 0.3)

  if (pct) {
    l[, lab := fifelse(!is.na(val) & abs(val) >= min_label, percent(val, accuracy = 1), "")]
    g <- g +
      geom_text(data = l, aes(label = lab, colour = comp),
                position = position_stack(vjust = 0.5), size = 3) +
      scale_colour_manual(values = text_cols, guide = "none") +
      scale_y_continuous(labels = percent)
  }

  g + facet_grid(facet) +
    scale_fill_manual(values = fills, breaks = names(fills)) +
    labs(x = "UprootRate (proportion of uprooted individuals [d^-1])", fill = NULL, 
         y = if (pct) paste0("Proportion of biomass loss")
             else "Lost biomass [g m-2]")
}

w1 <- 3 + 3 * length(k_levels)

# 01 absolut, gesamt
ggsave(file.path(out_dir, "01_verlustbilanz_absolut.png"),
       bar_plot(to_long(pd, c("u_f", "k_f")), . ~ k_f,
                "Biomass loss: grazing, uprooting and other losses"),
       width = w1, height = 5, dpi = 250, bg = "white")

# 02 Prozent, gesamt
ggsave(file.path(out_dir, "02_verlustbilanz_prozent.png"),
       bar_plot(to_long(to_pct(pd), c("u_f", "k_f")), . ~ k_f,
                "Composition of the biomass loss", pct = TRUE),
       width = w1, height = 5, dpi = 250, bg = "white")

# 03 absolut, je Tiefe
ggsave(file.path(out_dir, "03_verlustbilanz_absolut_tiefe.png"),
       bar_plot(to_long(pd_d, c("u_f", "k_f", "depth_f")), depth_f ~ k_f,
                "Biomass loss by depth"),
       width = w1, height = 10, dpi = 250, bg = "white")

# 04 Prozent, je Tiefe
ggsave(file.path(out_dir, "04_verlustbilanz_prozent_tiefe.png"),
       bar_plot(to_long(to_pct(pd_d), c("u_f", "k_f", "depth_f")), depth_f ~ k_f,
                "Composition of the biomass loss by depth", pct = TRUE),
       width = w1, height = 10, dpi = 250, bg = "white")

message("Fertig. Ergebnisse in: ", out_dir)

# ============================================================================
# 9. TIEFE NUR FÜR EINEN KD-WERT
# ============================================================================
k_depth <- 0.1   # Kd-Increase für die Tiefenabbildungen

pd_d_k <- pd_d[abs(UprootKdIncrease - k_depth) < 1e-9]   # Basis bleibt erhalten
stopifnot(nrow(pd_d_k) > 0)

sub_k <- paste0("Kd-Increase = ", k_depth, " m\u207B\u00B9")
w2 <- 13   # vier Tiefen nebeneinander

# 05 absolut, je Tiefe
ggsave(file.path(out_dir, "05_verlustbilanz_absolut_tiefe_kd0.1.png"),
       bar_plot(to_long(pd_d_k, c("u_f", "depth_f")), . ~ depth_f, "") +
         labs(subtitle = sub_k),
       width = w2, height = 5, dpi = 250, bg = "white")

# 06 Prozent, je Tiefe
ggsave(file.path(out_dir, "06_verlustbilanz_prozent_tiefe_kd0.1.png"),
       bar_plot(to_long(to_pct(pd_d_k), c("u_f", "depth_f")), . ~ depth_f, "", pct = TRUE) +
         labs(subtitle = sub_k),
       width = w2, height = 5, dpi = 250, bg = "white")

# ============================================================================
# 10. AUSGESTORBEN (Sommermittel <= thr_alive)
# ============================================================================
# Art-Tiefen, die in einem Lauf komplett fehlen, zählen als 0 (= tot)
ref <- ctrl_s[, ..key]
dead_all <- rbindlist(lapply(unique(all_d$run), function(r) {
  z <- merge(ref, all_d[run == r, c(key, "bio_scen"), with = FALSE],
             by = key, all.x = TRUE)
  z[is.na(bio_scen), bio_scen := 0]
  z[, run := r]
  z
}))
dead_all[, dead := bio_scen <= thr_alive]
dead_all <- merge(dead_all,
                  scen[, .(run, kind, UprootRate, UprootKdIncrease)], by = "run")

agg_dead <- function(by) dead_all[, .(n_art_tiefe = .N,
                                      n_dead      = sum(dead),
                                      share_dead  = round(100 * mean(dead), 1)),
                                  by = by]
dead_tot   <- agg_dead(sc_by)
dead_tot_d <- agg_dead(c(sc_by, "depth"))

# --- (a) gesamt: eine Zahl je UprootRate x Kd-Increase -----------------------
pt <- prep(dead_tot)
pt[, lab := paste0(share_dead, " % (", n_dead, "/", n_art_tiefe, ")")]
cat("\n=== Ausgestorben gesamt (Sommermittel <= ", thr_alive, " g m-2) ===\n", sep = "")
print(dcast(pt, u_f ~ k_f, value.var = "lab"))

# --- (b) je Tiefe, nur Kd = k_depth -----------------------------------------
pt_d <- prep(dead_tot_d)[abs(UprootKdIncrease - k_depth) < 1e-9]
pt_d[, depth_f := factor(paste0(abs(depth), " m (n = ",
                                dep_n$n[match(depth, dep_n$depth)], ")"),
                         levels = dl)]
pt_d[, lab := paste0(share_dead, " % (", n_dead, "/", n_art_tiefe, ")")]
cat("\n=== Ausgestorben je Tiefe, Kd-Increase = ", k_depth, " ===\n", sep = "")
print(dcast(pt_d, u_f ~ depth_f, value.var = "lab"))

# --- Export: welche Art-Tiefen sind wo ausgestorben --------------------------
dead_sp <- dead_all[dead == TRUE,
                    .(run, UprootRate, UprootKdIncrease, speciesID,
                      tiefe_m = abs(depth), bio_scen = round(bio_scen, 3))]
fwrite_de(dead_sp[order(UprootKdIncrease, UprootRate, tiefe_m)],
          "ausgestorbene_arten.csv")
fwrite_de(dead_tot,   "ausgestorben_gesamt.csv")
fwrite_de(dead_tot_d, "ausgestorben_je_tiefe.csv")