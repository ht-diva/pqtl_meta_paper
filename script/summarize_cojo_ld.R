#=============================#
# This script summarize LD (r) between 
# COJO variants for loci with secondary pQTLs.
# Author: Dariush Ghasemi
# Date: Dec9, 2026
#=============================#

library(glue)
library(tidyr)
library(stringr)
library(purrr)

# Read COJO results for pQTL meta-analysis
path_pipe <- "/scratch/dariush.ghasemi/projects/pqtl_conditional"
path_cojo <- glue(path_pipe, "/results/meta_correct_sdy/cojo/collected_credible_sets.csv")
path_freez <- "/exchange/healthds/pQTL/results/META_CHRIS_INTERVAL/Locus_breaker_cojo_frozen_version_1812024/"
path_lb_cistrans <- "mapped_LB_gp_ann_va_ann_bl_ann_collapsed_hf_ann.csv"
path_lb <- glue(path_freez, path_lb_cistrans)


lb_meta <- data.table::fread(path_lb)
cojo <- data.table::fread(path_cojo)


# Save GWAS path for aptamers with secondary signals
cojo %>% summarise(
  n_cojo = n(),
  .by = c(seqid, locus)
  ) %>%
  filter(n_cojo > 1) %>%
  distinct(seqid) %>%
  transmute(
    path_gwas = paste0(
      "/exchange/healthds/pQTL/results/META_CHRIS_INTERVAL/qced_sumstats_digits_not_flipped_filtered/output/",
      seqid, "/", seqid, ".gwaslab.tsv.bgz")
    ) %>%
  data.table::fwrite(
    glue(path_pipe, "/conf/path_meta_secondary.txt"),
    quote = F, row.names = F, col.names = F
    )


# LD (r) files created by pQTL conditional pipe
ld_files <- list.files(
  path = "/scratch/dariush.ghasemi/projects/pqtl_conditional/results/meta_secondary/cojo",
  pattern = "*_cojo_ldr.tsv",
  recursive = TRUE,
  full.names = TRUE
)



prepare_ld <- function(path){
  
  data.table::fread(path) %>%
    pivot_longer(cols = - SNP, names_to = "SNP2", values_to = "r") %>%
    filter(!is.na(r)) %>%
    mutate(filename = path)
}


combined_ld <- map_dfr(ld_files, prepare_ld)


pairwise_ld <- combined_ld %>%
  mutate(
    locuseq = basename(filename),
    seqid = str_extract(locuseq, "seq.(\\d)+.(\\d)+"),
    locus = str_extract(locuseq, "chr(\\d)+_(\\d)+_(\\d)+"),
    r_abs = abs(r)
    ) %>%
  select(- filename, - locuseq) %>%
  filter(
    !str_equal(SNP, SNP2), # remove NLRP12 loci
    !locus %in% c(
      "chr19_54290386_54348366",
      "chr19_54290386_54352596",
      "chr19_54290386_54375768",
      "chr19_54290386_54376122",
      "chr19_54290386_54372368",
      "chr19_54286390_54376122") 
    )



summary_ld <- pairwise_ld %>%
  summarize(
    n_cojo = n_distinct(c(SNP, SNP2)),
    n_pair = n(),
    r_mean = mean(r_abs),
    r_median = median(r_abs),
    r_min = min(r_abs),
    r_max = max(r_abs),
    .by = c(seqid, locus)
    ) %>%
  left_join(
    lb_meta %>%
      mutate(locus = str_c("chr", chr, "_", start, "_", end)) %>% 
      select(seqid=phenotype_id, locus, cis_or_trans),
    join_by(seqid, locus)
    )

# median of max. LD (r) for cis/trans
label_value <- summary_ld |>
  summarise(
    r_max_median = round(median(r_max), 3),
    .by = "cis_or_trans"
    ) |> pull()


# Histogram
summary_ld %>%
  ggplot(aes(r_max, fill = cis_or_trans))+
  geom_histogram(color = "grey90", binwidth = 0.05) +
  geom_vline(xintercept = label_value, lty = 2, color = "orange2") +
  annotate(
    "text", size = 3.5,
    x = c(0.19, 0.33),
    y = c(270, 240),
    label = c(
      paste0("Median |r|\n= ", label_value[1]),
      paste0("Median |r| = ", label_value[2]))
      ) +
  scale_x_continuous(breaks = seq(0,1, .1)) +
  scale_y_continuous(breaks = seq(0,300, 50)) +
  scale_fill_manual(values = c("#69b3a2", "#404080")) +
  labs(
    title = "Distribution of maximum of absolute LD (r) between conditional varinats at each locus", 
    x = "Maximum of |r| for each pQTL",
    y = "Number of pQTLs",
    fill = "Locus"
  )+
  theme_light() +
  theme(
    legend.position = c(.91, .8),
    legend.background = element_blank(),
    legend.title = element_text(size = 14, face = 2),
    legend.text = element_text(size = 14, face = 3),
    axis.title = element_text(size = 13, face = 1),
    axis.text = element_text(size = 11, face = 1),
    axis.ticks.length = unit(3, "mm")
  )



ggsave("~/output_plot/09-Dec-26_median_ldr_for_cojo_variants_cis_trans.png",
       width = 8, height = 6, dpi = 200)


write.csv(combined_ld, "09-Dec-26_cojo_ldr_combined.csv", row.names = F)
write.csv(pairwise_ld, "09-Dec-26_cojo_ldr_combined_tidied.csv", row.names = F)
write.csv(summary_ld, "09-Dec-26_cojo_ldr_combined_summary.csv", row.names = F)

