#!/usr/bin/env Rscript
# Fig. S4: ROH length-class composition per individual (PLINK --homozyg output)
#   arg1 = PLINK .hom file
#   arg2 = autosomal genome length in kb (36 autosomes of CamDro3 = 1,933,900 kb)
#   arg3 = output file prefix

suppressPackageStartupMessages(library(ggplot2))

args      <- commandArgs(trailingOnly = TRUE)
hom_file  <- ifelse(length(args) >= 1, args[1], "D:/1_PROJECT_BOX/3.Camel_Project/codes/new_data/roh/cohort.roh_wgs.hom")
genome_kb <- ifelse(length(args) >= 2, as.numeric(args[2]), 1933900)
out       <- ifelse(length(args) >= 3, args[3], "Fig_S4_ROH_classes")

# ---- Sample labels and groups (edit here if IDs change) ----
labels <- c(Camelpuri = "Cambelpuri", mareecha = "Mareecha", Thari = "Thari",
            Lassi = "Lassi", KalaChitta = "Kala-Chitta", Kharani = "Kharani")
country <- c(ERR6892504 = "SA", ERR6892507 = "SA",
             ERR12354388 = "KW", ERR12354389 = "KW", ERR13164945 = "KW", ERR13164947 = "KW",
             ERR12304555 = "OM", ERR12304540 = "OM", ERR12304549 = "OM", ERR12304565 = "OM")

# ---- Read ROH segments (whitespace-delimited; KB = segment length in kb) ----
hom <- read.table(hom_file, header = TRUE, stringsAsFactors = FALSE)
hom$class <- cut(hom$KB, breaks = c(0, 1000, 2000, 5000, Inf), right = FALSE,
                 labels = c("0.5-1 Mb", "1-2 Mb", "2-5 Mb", "> 5 Mb"))

# ---- Summarise per individual and class ----
agg <- aggregate(KB ~ IID + class, data = hom, FUN = sum)
cnt <- aggregate(KB ~ IID + class, data = hom, FUN = length)
names(cnt)[3] <- "N"
agg <- merge(agg, cnt, by = c("IID", "class"))
agg$Mb <- agg$KB / 1000

tot <- aggregate(KB ~ IID, data = hom, FUN = sum)
tot$FROH  <- tot$KB / genome_kb
tot$group <- ifelse(tot$IID %in% names(labels), "Pakistan", "Arabian Peninsula")
tot$label <- ifelse(tot$IID %in% names(labels), labels[tot$IID],
                    paste0(tot$IID, " (", country[tot$IID], ")"))
tot <- tot[order(tot$group != "Pakistan", -tot$FROH), ]

agg <- merge(agg, tot[, c("IID", "group", "label")], by = "IID")
agg$label <- factor(agg$label, levels = tot$label)
tot$label <- factor(tot$label, levels = tot$label)
agg$group <- factor(agg$group, levels = c("Pakistan", "Arabian Peninsula"))
tot$group <- factor(tot$group, levels = c("Pakistan", "Arabian Peninsula"))

# ---- Write the numbers behind the figure ----
wide <- reshape(agg[, c("label", "class", "N")], idvar = "label", timevar = "class",
                direction = "wide")
write.csv(merge(tot[, c("label", "group", "FROH")], wide, by = "label"),
          paste0(out, "_data.csv"), row.names = FALSE)

# ---- Plot ----
pal <- c("#C6DBEF", "#6BAED6", "#2171B5", "#08306B")   # one hue, light to dark

p <- ggplot(agg, aes(x = label, y = Mb, fill = class)) +
  geom_col(width = 0.72, colour = "white", linewidth = 0.25) +
  geom_text(data = tot, aes(x = label, y = KB / 1000, label = sprintf("%.3f", FROH)),
            inherit.aes = FALSE, vjust = -0.5, size = 2.3, colour = "grey20") +
  facet_grid(. ~ group, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = pal, name = "ROH length") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
  labs(x = NULL, y = "Total ROH length (Mb)") +
  theme_classic(base_size = 8) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, colour = "grey15"),
        strip.background = element_blank(),
        strip.text = element_text(face = "bold", size = 8),
        panel.grid.major.y = element_line(colour = "grey90", linewidth = 0.3),
        legend.position = "top", legend.key.size = unit(3, "mm"),
        legend.title = element_text(size = 7.5), legend.text = element_text(size = 7.5))

ggsave(paste0(out, ".pdf"),  p, width = 174, height = 95, units = "mm")
ggsave(paste0(out, ".tiff"), p, width = 174, height = 95, units = "mm", dpi = 600,
       compression = "lzw")
ggsave(paste0(out, ".png"),  p, width = 174, height = 95, units = "mm", dpi = 300)
cat("Done:", out, "(.pdf .tiff .png and _data.csv)\n")
