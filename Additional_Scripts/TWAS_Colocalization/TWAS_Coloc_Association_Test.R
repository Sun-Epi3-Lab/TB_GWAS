## TWAS / colocalization - association test
##
## FUSION.assoc_test (Gusev et al., http://gusevlab.org/projects/fusion/),
## with colocalization wrapped so that a failure on one gene does not halt
## the run.

suppressMessages(library(plink2R))
suppressMessages(library("optparse"))

option_list = list(
  make_option("--sumstats", action="store", default=NA, type='character',
              help="Path to summary statistics (must have SNP and Z column headers) [required]"),
  make_option("--out", action="store", default=NA, type='character',
              help="Path to output files [required]"),
  make_option("--weights", action="store", default=NA, type='character',
              help="File listing molecular weight RDat files (must have columns WGT,ID,CHR,P0,P1) [required]"),
  make_option("--weights_dir", action="store", default=NA, type='character',
              help="Path to directory where weight files (WGT column) are stored [required]"),
  make_option("--ref_ld_chr", action="store", default=NA, type='character',
              help="Prefix to reference LD files in binary PLINK format by chromosome [required]"),
  make_option("--force_model", action="store", default=NA, type='character',
              help="Force specific predictive model to be used, no flag (default) means select most significant cross-val. Options: blup,lasso,top1,enet"),
  make_option("--max_impute", action="store", default=0.5, type='double',
              help="Maximum fraction of SNPs allowed to be missing per gene (will be imputed using LD). [default: %default]"),
  make_option("--min_r2pred", action="store", default=0.7, type='double',
              help="Minimum average LD-based imputation accuracy allowed for expression weight SNP Z-scores. [default: %default]"),
  make_option("--perm", action="store", default=0, type='integer',
              help="Maximum number of permutations to perform for each feature test [default: 0/off]"),
  make_option("--perm_minp", action="store", default=0.05, type='double',
              help="Minimum p-value for which to initiate permutation test, if --perm flag present [default: %default]"),
  make_option("--chr", action="store", default=NA, type='character',
              help="Chromosome to analyze, currently only single chromosome analyses are performed [required]"),
  make_option("--coloc_P", action="store", default=NA, type='double',
              help="P-value below which to compute COLOC statistic [Giambartolomei et al PLoS Genet 2013]\nRequires coloc library installed and --GWASN flag. [default NA/off]"),
  make_option("--GWASN", action="store", default=NA, type='integer',
              help="Total GWAS/sumstats sample size for inference of standard GWAS effect size."),
  make_option("--PANELN", action="store", default=NA, type='character',
              help="File listing sample size for each panel for inference of standard QTL effect size, cross-referenced against 'PANEL' column in weights file")
)

opt = parse_args(OptionParser(option_list=option_list))


## ---- Allele QC ----
## Flags strand-ambiguous SNPs for removal and allele-flipped SNPs for
## sign correction.

allele.qc = function(a1, a2, ref1, ref2) {
  a1 = toupper(a1)
  a2 = toupper(a2)
  ref1 = toupper(ref1)
  ref2 = toupper(ref2)

  ref = ref1
  flip = ref
  flip[ref == "A"] = "T"
  flip[ref == "T"] = "A"
  flip[ref == "G"] = "C"
  flip[ref == "C"] = "G"
  flip1 = flip

  ref = ref2
  flip = ref
  flip[ref == "A"] = "T"
  flip[ref == "T"] = "A"
  flip[ref == "G"] = "C"
  flip[ref == "C"] = "G"
  flip2 = flip

  snp = list()
  snp[["keep"]] = !((a1=="A" & a2=="T") | (a1=="T" & a2=="A") | (a1=="C" & a2=="G") | (a1=="G" & a2=="C"))
  snp[["keep"]][ a1 != "A" & a1 != "T" & a1 != "G" & a1 != "C" ] = F
  snp[["keep"]][ a2 != "A" & a2 != "T" & a2 != "G" & a2 != "C" ] = F
  snp[["flip"]] = (a1 == ref2 & a2 == ref1) | (a1 == flip2 & a2 == flip1)

  return(snp)
}


## ---- Load inputs ----

sumstat = read.table(opt$sumstats, head=T, as.is=T)

wgtlist = read.table(opt$weights, head=T, as.is=T)
wgtlist = wgtlist[ as.character(wgtlist$CHR) == as.character(opt$chr) , ]
chr = unique(wgtlist$CHR)

N = nrow(wgtlist)
out.tbl = data.frame( "PANEL" = rep(NA,N) , "FILE" = character(N) , "ID" = character(N) , "CHR" = numeric(N) , "P0" = character(N) , "P1" = character(N) , "HSQ" = numeric(N) , "BEST.GWAS.ID" = character(N) , "BEST.GWAS.Z" = numeric(N) , "EQTL.ID" = character(N) , "EQTL.R2" = numeric(N) , "EQTL.Z" = numeric(N) , "EQTL.GWAS.Z" = numeric(N) , "NSNP" = numeric(N) , "NWGT" = numeric(N) , "MODEL" = character(N) , "MODELCV.R2" = character(N) , "MODELCV.PV" = character(N) , "TWAS.Z" = numeric(N) , "TWAS.P" = numeric(N) , stringsAsFactors=FALSE )

if ( !is.na(opt$coloc_P) ) {
  if ( is.na(opt$GWASN) || opt$GWASN < 1 ) {
    stop("--GWASN must be a positive integer for colocalization")
  }
  if ( sum(names(wgtlist) == "N") == 0 ) {
    if ( sum(names(wgtlist) == "PANEL") == 0 || is.na(opt$PANELN) ) {
      stop("Colocalization needs an 'N' column in the weights file, or a 'PANEL' column with --PANELN")
    } else {
      paneln = read.table(opt$PANELN, as.is=T, head=T, sep='\t')
      m = match( wgtlist$PANEL , paneln$PANEL )
      wgtlist$N = paneln$N[ m ]
    }
  }
  suppressMessages(library('coloc'))
  out.tbl$COLOC.PP0 = as.numeric(rep(NA,N))
  out.tbl$COLOC.PP1 = as.numeric(rep(NA,N))
  out.tbl$COLOC.PP2 = as.numeric(rep(NA,N))
  out.tbl$COLOC.PP3 = as.numeric(rep(NA,N))
  out.tbl$COLOC.PP4 = as.numeric(rep(NA,N))
}

if ( !is.na(opt$perm) && opt$perm > 0 ) {
  out.tbl$PERM.PV = numeric(N)
  out.tbl$PERM.N = numeric(N)
  out.tbl$PERM.ANL_PV = numeric(N)
  permz = qnorm(opt$perm_minp/2, lower.tail=F)
}

genos = read_plink(paste(opt$ref_ld_chr, chr, sep=''), impute="avg")


## ---- Match summary statistics to the LD reference ----

m = match( genos$bim[,2] , sumstat$SNP )
sum.missing = is.na(m)
sumstat = sumstat[m,]
sumstat$SNP = genos$bim[,2]
sumstat$A1[ sum.missing ] = genos$bim[sum.missing,5]
sumstat$A2[ sum.missing ] = genos$bim[sum.missing,6]

qc = allele.qc( sumstat$A1 , sumstat$A2 , genos$bim[,5] , genos$bim[,6] )

sumstat$Z[ qc$flip ] = -1 * sumstat$Z[ qc$flip ]
sumstat$A1[ qc$flip ] = genos$bim[qc$flip,5]
sumstat$A2[ qc$flip ] = genos$bim[qc$flip,6]

if ( sum(!qc$keep) > 0 ) {
  genos$bim = genos$bim[qc$keep,]
  genos$bed = genos$bed[,qc$keep]
  sumstat = sumstat[qc$keep,]
}


## ---- Per-gene TWAS ----

FAIL.ctr = 0

for ( w in 1:nrow(wgtlist) ) {

  gene = wgtlist$ID[w]

  wgt.file = paste(opt$weights_dir, "/", wgtlist$WGT[w], sep='')
  load(wgt.file)
  wgt.matrix[is.na(wgt.matrix)] = 0

  m = match( snps[,2] , genos$bim[,2] )
  m.keep = !is.na(m)
  snps = snps[m.keep,]
  wgt.matrix = wgt.matrix[m.keep,,drop=F]
  cur.genos = scale(genos$bed[,m[m.keep]])
  cur.bim = genos$bim[m[m.keep],]

  qc = allele.qc( snps[,5] , snps[,6] , cur.bim[,5] , cur.bim[,6] )
  wgt.matrix[qc$flip,] = -1 * wgt.matrix[qc$flip,]

  cur.FAIL = FALSE

  m = match(cur.bim[,2] , sumstat$SNP)
  cur.Z = sumstat$Z[m]

  row.rsq = grep( "rsq" , rownames(cv.performance) )
  row.pval = grep( "pval" , rownames(cv.performance) )

  if ( !is.na(opt$force_model) ) {
    mod.best = which( colnames(wgt.matrix) == opt$force_model )
    if ( length(mod.best) == 0 ) {
      cat(gene, ": requested model not available\n")
      cur.FAIL = TRUE
    }
  } else {
    mod.best = which.min(apply(cv.performance[row.pval,,drop=F], 2, min, na.rm=T))
  }

  if ( length(mod.best) == 0 ) {
    cat(gene, ": no predictive model, skipped\n")
    FAIL.ctr = FAIL.ctr + 1
    next
  }

  if ( sum(wgt.matrix[, mod.best] != 0) == 0 ) {
    cat(gene, ": no non-zero expression weights\n")
    cur.FAIL = TRUE
  }

  if ( substr( (colnames(cv.performance))[ mod.best ],1,4) == "top1" ) wgt.matrix[ -which.max(wgt.matrix[,mod.best]^2) , mod.best] = 0

  if ( length(cur.Z) == 0 ) {
    cat(gene, ": no overlapping SNPs\n")
    cur.FAIL = TRUE
    out.tbl$NSNP[w] = NA
  } else if ( !cur.FAIL ) {
    cur.LD = t(cur.genos) %*% cur.genos / (nrow(cur.genos)-1)
    out.tbl$NSNP[w] = nrow(cur.LD)
    cur.miss = is.na(cur.Z)

    if ( sum(cur.miss) != 0 ) {
      if ( sum(!cur.miss) == 0 ) {
        cat(gene, ": no overlapping GWAS Z-scores\n")
        cur.FAIL = TRUE
      } else if ( mean(cur.miss) > opt$max_impute ) {
        cat(gene, ": too many missing GWAS Z-scores (", sum(cur.miss), "/", length(cur.miss), ")\n")
        cur.FAIL = TRUE
      } else {
        cur.wgt = cur.LD[cur.miss,!cur.miss] %*% solve( cur.LD[!cur.miss,!cur.miss] + 0.1 * diag(sum(!cur.miss)) )
        cur.impz = cur.wgt %*% cur.Z[!cur.miss]
        cur.r2pred = diag( cur.wgt %*% cur.LD[!cur.miss,!cur.miss] %*% t(cur.wgt) )
        cur.Z[cur.miss] = cur.impz / sqrt(cur.r2pred)

        all.r2pred = rep(1, length(cur.Z))
        all.r2pred[ cur.miss ] = cur.r2pred
        if ( sum(is.na(all.r2pred)) != 0 ) {
          cat(gene, ": missing GWAS Z-scores could not be imputed\n")
          cur.FAIL = TRUE
        } else if ( mean( all.r2pred[ wgt.matrix[,mod.best] != 0 ] ) < opt$min_r2pred ) {
          cat(gene, ": Z-score imputation r2 below threshold\n")
          cur.FAIL = TRUE
        }
      }
    }

    if ( !cur.FAIL ) {
      cur.twasz = wgt.matrix[,mod.best] %*% cur.Z
      cur.twasr2pred = wgt.matrix[,mod.best] %*% cur.LD %*% wgt.matrix[,mod.best]

      if ( cur.twasr2pred > 0 ) {
        cur.twas = cur.twasz / sqrt(cur.twasr2pred)

        if ( !is.na(opt$perm) && opt$perm > 0 && cur.twas^2 > permz^2 ) {
          perm.twas = rep(NA, opt$perm)
          perm.pval = NA
          for ( i in 1:opt$perm ) {
            perm.wgt = wgt.matrix[ sample( nrow(wgt.matrix) ) , mod.best ]
            perm.twas[i] = perm.wgt %*% cur.Z / sqrt( perm.wgt %*% cur.LD %*% perm.wgt )

            if ( sum(perm.twas[1:i]^2 > cur.twas[1]^2) > 10 ) {
              perm.pval = (sum(perm.twas[1:i]^2 > cur.twas[1]^2) + 1) / (i+1)
              perm.N = i+1
              break()
            }
          }

          if ( is.na(perm.pval) ) {
            perm.pval = sum(perm.twas^2 > cur.twas[1]^2) / opt$perm
            perm.N = opt$perm
            anal.zscore = ( cur.twas[1] - 0 ) / sd( perm.twas , na.rm=T )
          } else {
            anal.zscore = NA
          }

          out.tbl$PERM.PV[w] = perm.pval
          out.tbl$PERM.N[w] = perm.N
          out.tbl$PERM.ANL_PV[w] = 2*pnorm(abs(anal.zscore), lower.tail=F)
        }
      } else {
        cat(gene, ": zero predictive accuracy\n")
        cur.FAIL = T
      }
    }
  }

  if ( sum(names(wgtlist) == "PANEL") == 1 ) out.tbl$PANEL[w] = wgtlist$PANEL[w]
  out.tbl$FILE[w] = wgt.file
  out.tbl$CHR[w] = wgtlist$CHR[w]
  out.tbl$P0[w] = wgtlist$P0[w]
  out.tbl$P1[w] = wgtlist$P1[w]
  out.tbl$ID[w] = wgtlist$ID[w]
  if ( exists("hsq") ) {
    out.tbl$HSQ[w] = hsq[1]
  }
  out.tbl$MODEL[w] = colnames( cv.performance )[ mod.best ]
  out.tbl$MODELCV.R2[w] = paste(format(cv.performance[row.rsq,mod.best], digits=2, trim=T), collapse=',')
  out.tbl$MODELCV.PV[w] = paste(format(cv.performance[row.pval,mod.best], digits=2, trim=T), collapse=',')

  eqtlmod = colnames(wgt.matrix) == "top1"
  topeqtl = which.max( wgt.matrix[,eqtlmod]^2 )

  if ( cur.FAIL || sum(eqtlmod) == 0 || length(topeqtl) == 0 || is.na(topeqtl) ) {
    out.tbl$EQTL.ID[w] = NA
    out.tbl$EQTL.R2[w] = NA
    out.tbl$EQTL.Z[w] = NA
    out.tbl$EQTL.GWAS.Z[w] = NA
  } else {
    out.tbl$EQTL.ID[w] = rownames(wgt.matrix)[topeqtl]
    out.tbl$EQTL.R2[w] = cv.performance[1,eqtlmod]
    out.tbl$EQTL.Z[w] = wgt.matrix[ topeqtl , eqtlmod ]
    out.tbl$EQTL.GWAS.Z[w] = cur.Z[ topeqtl ]
  }

  topgwas = which.max( cur.Z^2 )
  if ( !cur.FAIL && length(topgwas) != 0 && !is.na(topgwas) ) {
    out.tbl$BEST.GWAS.ID[w] = snps[ topgwas , 2 ]
    out.tbl$BEST.GWAS.Z[w] = cur.Z[ topgwas ]
  } else {
    out.tbl$BEST.GWAS.ID[w] = NA
    out.tbl$BEST.GWAS.Z[w] = NA
  }

  if ( !cur.FAIL ) {
    out.tbl$NWGT[w] = sum( wgt.matrix[,mod.best] != 0 )
    out.tbl$TWAS.Z[w] = cur.twas
    out.tbl$TWAS.P[w] = 2*(pnorm( abs(out.tbl$TWAS.Z[w]) , lower.tail=F))
  } else {
    out.tbl$TWAS.Z[w] = NA
    out.tbl$TWAS.P[w] = NA
  }

  ## ---- Colocalization ----

  if ( !is.na(opt$coloc_P) && !is.na(out.tbl$TWAS.Z[w]) && out.tbl$TWAS.P[w] < opt$coloc_P && !is.na(wgtlist$N[w]) ) {

    b1 = wgt.matrix[,eqtlmod] / sqrt(wgtlist$N[w])
    b2 = cur.Z / sqrt(opt$GWASN)

    vb1 = rep(1/wgtlist$N[w], length(b1))
    vb2 = rep(1/opt$GWASN, length(b2))

    try_clc = try(
      suppressMessages(capture.output(
        clc <- coloc.abf(
          dataset1 = list(
            beta = as.numeric(b1),
            varbeta = as.numeric(vb1),
            type = "quant",
            N = as.numeric(wgtlist$N[w]),
            sdY = 1,
            snp = as.character(cur.bim[,2])
          ),
          dataset2 = list(
            beta = as.numeric(b2),
            varbeta = as.numeric(vb2),
            type = "quant",
            N = as.numeric(opt$GWASN),
            sdY = 1,
            snp = as.character(cur.bim[,2])
          )
        )
      )),
      silent = TRUE
    )

    if ( !inherits(try_clc, "try-error") ) {
      out.tbl$COLOC.PP0[w] = round(clc$summary[2], 3)
      out.tbl$COLOC.PP1[w] = round(clc$summary[3], 3)
      out.tbl$COLOC.PP2[w] = round(clc$summary[4], 3)
      out.tbl$COLOC.PP3[w] = round(clc$summary[5], 3)
      out.tbl$COLOC.PP4[w] = round(clc$summary[6], 3)
    } else {
      cat(gene, ": colocalization failed\n")
    }
  }

  if ( cur.FAIL ) FAIL.ctr = FAIL.ctr + 1
}

cat("Analysis completed.\n")
cat(FAIL.ctr, "/", nrow(wgtlist), "genes were skipped\n")


## ---- Output ----
## Results in the MHC are written separately, as in FUSION, because of the
## complex LD structure in that region.

mhc = as.numeric(out.tbl$CHR) == 6 & as.numeric(out.tbl$P0) > 26e6 & as.numeric(out.tbl$P1) < 34e6

out.tbl$P0 = apply( as.matrix(out.tbl$P0) , 1 , toString )
out.tbl$P1 = apply( as.matrix(out.tbl$P1) , 1 , toString )

if ( sum( mhc ) > 0 ) {
  write.table( format( out.tbl[mhc,] , digits=3 ) , quote=F , row.names=F , sep='\t' , file=paste(opt$out,".MHC",sep='') )
}
write.table( format( out.tbl[!mhc,] , digits=3 ) , quote=F , row.names=F , sep='\t' , file=opt$out )
