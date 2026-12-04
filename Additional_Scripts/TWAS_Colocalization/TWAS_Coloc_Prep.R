## TWAS / colocalization - input preparation
## Formats the chromosome 13 meta-analysis summary statistics for FUSION and
## subsets the GTEx whole blood weights to the +/-500kb window around the
## lead variant.
##
## The meta-analysis is in GRCh38 and the FUSION LD reference panel is in
## GRCh19, so positions are lifted over before matching. The chain file
## (hg38ToHg19.over.chain, unzipped) is from UCSC.

library(data.table)

sumstats_file = "META_GENESIS_TB_GWAS_Resistance_1.tbl"
chain_file = "hg38ToHg19.over.chain"
ldref_bim = "LDREF/1000G.ALL.13.bim"
pos_file = "WEIGHTS/GTExv8.ALL.Whole_Blood.pos"

lead_pos = 108506112
window = 500000


## ---- Chain file parser ----

parse_chain_file = function(chain_file, target_chrom) {
  lines = readLines(chain_file)
  chains = list()
  cur_header = NULL
  cur_blocks = list()

  for (line in lines) {
    line = trimws(line)
    if (startsWith(line, "chain")) {
      if (!is.null(cur_header) && cur_header$tName == target_chrom) {
        chains[[length(chains) + 1]] = list(header = cur_header, blocks = cur_blocks)
      }
      p = strsplit(line, "\\s+")[[1]]
      cur_header = list(tName = p[3], tStart = as.numeric(p[6]),
                        qStrand = p[10], qStart = as.numeric(p[11]))
      cur_blocks = list()
    } else if (nchar(line) > 0) {
      cur_blocks[[length(cur_blocks) + 1]] = as.numeric(strsplit(line, "\\s+")[[1]])
    }
  }
  if (!is.null(cur_header) && cur_header$tName == target_chrom) {
    chains[[length(chains) + 1]] = list(header = cur_header, blocks = cur_blocks)
  }
  chains
}

build_block_table = function(chains) {
  all_blocks = list()
  for (ch in chains) {
    if (ch$header$qStrand != "+") next
    tPos = ch$header$tStart
    qPos = ch$header$qStart
    for (blk in ch$blocks) {
      size = blk[1]
      all_blocks[[length(all_blocks) + 1]] = data.table(
        tStart = tPos, tEnd = tPos + size, qStart = qPos)
      if (length(blk) == 3) {
        tPos = tPos + size + blk[2]
        qPos = qPos + size + blk[3]
      } else {
        tPos = tPos + size
        qPos = qPos + size
      }
    }
  }
  rbindlist(all_blocks)
}

lift_positions = function(positions_0based, block_tbl) {
  setorder(block_tbl, tStart)
  out = rep(NA_real_, length(positions_0based))
  idx = findInterval(positions_0based, block_tbl$tStart)
  valid = which(idx > 0 & idx <= nrow(block_tbl))
  in_block = valid[positions_0based[valid] < block_tbl$tEnd[idx[valid]]]
  out[in_block] = block_tbl$qStart[idx[in_block]] +
    (positions_0based[in_block] - block_tbl$tStart[idx[in_block]])
  out
}


## ---- Summary statistics: chromosome 13, lifted to hg19 ----

meta = fread(sumstats_file, header = TRUE)
parts = tstrsplit(meta$MarkerName, ":")
meta$CHR = gsub("chr", "", parts[[1]])
meta$POS = as.numeric(parts[[2]])
meta = meta[CHR == "13"]

chains = parse_chain_file(chain_file, "chr13")
block_tbl = build_block_table(chains)
meta$POS_hg19 = lift_positions(meta$POS - 1, block_tbl) + 1
meta = meta[!is.na(POS_hg19)]

meta$Z = meta$Effect / meta$StdErr
meta = meta[is.finite(Z)]
meta$A1 = toupper(meta$Allele1)
meta$A2 = toupper(meta$Allele2)


## ---- Match to LD reference rsIDs ----
## Handles allele order swaps and strand flips. Palindromic SNPs (A/T, C/G)
## cannot be strand-resolved and are dropped unless they match directly.

ref = fread(ldref_bim, header = FALSE,
            col.names = c("CHR", "SNP", "CM", "POS", "A1", "A2"))
ref$ID = paste0(ref$CHR, ":", ref$POS, ":", ref$A1, ":", ref$A2)
ref_lookup = ref[, .(ID, SNP)]

complement = function(x) chartr("ACGT", "TGCA", x)

meta$A1_comp = complement(meta$A1)
meta$A2_comp = complement(meta$A2)
meta$ID1 = paste0(meta$CHR, ":", meta$POS_hg19, ":", meta$A1, ":", meta$A2)
meta$ID2 = paste0(meta$CHR, ":", meta$POS_hg19, ":", meta$A2, ":", meta$A1)
meta$ID1_flip = paste0(meta$CHR, ":", meta$POS_hg19, ":", meta$A1_comp, ":", meta$A2_comp)
meta$ID2_flip = paste0(meta$CHR, ":", meta$POS_hg19, ":", meta$A2_comp, ":", meta$A1_comp)

meta$palindromic = (meta$A1 == "A" & meta$A2 == "T") | (meta$A1 == "T" & meta$A2 == "A") |
                   (meta$A1 == "C" & meta$A2 == "G") | (meta$A1 == "G" & meta$A2 == "C")

keep_cols = c("MarkerName", "SNP", "SNP_A1", "SNP_A2", "SNP_Z")

m1 = merge(meta, ref_lookup, by.x = "ID1", by.y = "ID")
m1[, `:=`(SNP_A1 = A1, SNP_A2 = A2, SNP_Z = Z)]

m2 = merge(meta, ref_lookup, by.x = "ID2", by.y = "ID")
m2[, `:=`(SNP_A1 = A2, SNP_A2 = A1, SNP_Z = -Z)]

m3 = merge(meta[palindromic == FALSE], ref_lookup, by.x = "ID1_flip", by.y = "ID")
m3[, `:=`(SNP_A1 = A1_comp, SNP_A2 = A2_comp, SNP_Z = Z)]

m4 = merge(meta[palindromic == FALSE], ref_lookup, by.x = "ID2_flip", by.y = "ID")
m4[, `:=`(SNP_A1 = A2_comp, SNP_A2 = A1_comp, SNP_Z = -Z)]

matched = unique(rbind(m1[, ..keep_cols], m2[, ..keep_cols],
                       m3[, ..keep_cols], m4[, ..keep_cols]), by = "MarkerName")

nrow(meta)
nrow(matched)

setnames(matched, c("SNP_A1", "SNP_A2", "SNP_Z"), c("A1", "A2", "Z"))
fusion_input = unique(matched[, .(SNP, A1, A2, Z)], by = "SNP")

fwrite(fusion_input, "TB_chr13_TWAS_input.txt", sep = "\t", quote = FALSE)


## ---- Weights: genes within +/-500kb of the lead variant ----
## The GTEx v8 weights are in GRCh38, so the window uses the original
## (unlifted) lead variant position.

pos = fread(pos_file, header = TRUE)
sub = pos[CHR == 13 & P0 <= (lead_pos + window) & P1 >= (lead_pos - window)]

nrow(sub)
sub[, .(ID, CHR, P0, P1)]

fwrite(sub, "Whole_Blood_chr13_window.pos", sep = "\t", quote = FALSE)
