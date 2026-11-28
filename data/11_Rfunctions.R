
#-----------------------------------------------------------
# a function to carry out statistical test of RDA
# this function was written by Capblancq et al. 2018 (DOI: 10.1111/1755-0998.12906).  it can summarize RDA result by using p-values
rdadapt<-function(rda,K){
  loadings<-rda$CCA$v[,1:as.numeric(K)]
  resscale <- apply(loadings, 2, scale)
  resmaha <- covRob(resscale, distance = TRUE, na.action= na.omit, estim="pairwiseGK")$dist
  lambda <- median(resmaha)/qchisq(0.5,df=K)
  reschi2test <- pchisq(resmaha/lambda,K,lower.tail=FALSE)
  qval <- qvalue(reschi2test)
  q.values_rdadapt<-qval$qvalues
  return(data.frame(p.values=reschi2test, q.values=q.values_rdadapt))
}

#-----------------------------------------------------------
# a function to make RDA biplots
plot.SNP_RDA <- function(rda, rda.x = 1 , rda.y = 2, dot.col = "blue", arrow.col = "black", snp.tag = NULL,
                         tag.col = "red", sig.snp.name = NULL, xlm = NULL, ylm = NULL){
  require(ggplot2)
  coord_snps <- rda$CCA$v[,c(rda.x, rda.y)]
  coord_env <- rda$CCA$biplot[,c(rda.x, rda.y)]

  if(!is.null(sig.snp.name)){
    snp.tag <- which(rownames(rda$CCA$v) %in% sig.snp.name)
  }



  if(is.null(snp.tag)){
    plotout <-
      ggplot() +
      geom_point(aes(x=coord_snps[,1], y=coord_snps[,2]), col = dot.col) +
      geom_segment(aes(xend=coord_env[,1]/10, yend=coord_env[,2]/10, x=0, y=0), colour=arrow.col, size=0.5, linetype=1, arrow=arrow(length = unit(0.02, "npc"))) +
      #geom_segment(aes(xend=coord_env[,1], yend=coord_env[,2], x=0, y=0), colour="black", size=0.5, linetype=1, arrow=arrow(length = unit(0.02, "npc"))) +
      geom_text(aes(x=1.2*coord_env[,1]/10, y=1.2*coord_env[,2]/10, label = row.names(coord_env)), size=3) +
      #geom_text(aes(x=1.2*coord_env[,1], y=1.2*coord_env[,2], label = row.names(coord_env)), size=3) +
      xlab(paste("RDA", rda.x)) + ylab(paste("RDA", rda.y)) +
      theme_bw() +
      theme(legend.position="none")
  }else{
    plotout <- ggplot() +
      geom_point(aes(x=coord_snps[-snp.tag,1], y=coord_snps[-snp.tag,2]), col = dot.col) +
      geom_point(aes(x=coord_snps[snp.tag,1], y=coord_snps[snp.tag,2]), col = tag.col) +
      geom_segment(aes(xend=coord_env[,1]/10, yend=coord_env[,2]/10, x=0, y=0), colour=arrow.col, size=0.5, linetype=1, arrow=arrow(length = unit(0.02, "npc"))) +
      #geom_segment(aes(xend=coord_env[,1], yend=coord_env[,2], x=0, y=0), colour="black", size=0.5, linetype=1, arrow=arrow(length = unit(0.02, "npc"))) +
      geom_text(aes(x=1.2*coord_env[,1]/10, y=1.2*coord_env[,2]/10, label = row.names(coord_env)), size=3) +
      #geom_text(aes(x=1.2*coord_env[,1], y=1.2*coord_env[,2], label = row.names(coord_env)), size=3) +
      xlab(paste("RDA", rda.x)) + ylab(paste("RDA", rda.y)) +
      theme_bw() +
      theme(legend.position="none")
  }
  if(!is.null(xlm) & !is.null(ylm)){
    plotout = plotout + xlim(xlm[1],xlm[2]) + ylim(ylm[1], ylm[2])
  }else{
    if(is.null(xlm) & !is.null(ylm)){
      plotout = plotout + ylim(ylm[1],ylm[2])
    }
    if(!is.null(xlm) & is.null(ylm)){
      plotout = plotout + xlim(xlm[1],xlm[2])
    }
  }
  print(plotout)

}
plot.Ind_RDA <- function(rda, rda.x = 1 , rda.y = 2, dot.col = "blue", arrow.col = "black",
                         xlm = NULL, ylm = NULL, arrow.scale = 1){
  require(ggplot2)
  coord_inds <- summary(rda)$sites[,c(rda.x, rda.y)]
  coord_env <- rda$CCA$biplot[,c(rda.x, rda.y)] * arrow.scale


  plotout <-
    ggplot() +
    geom_point(aes(x=coord_inds[,1], y=coord_inds[,2]), col = dot.col) +
    geom_segment(aes(xend=coord_env[,1], yend=coord_env[,2], x=0, y=0), colour=arrow.col, size=0.5, linetype=1, arrow=arrow(length = unit(0.02, "npc"))) +
    #geom_segment(aes(xend=coord_env[,1], yend=coord_env[,2], x=0, y=0), colour="black", size=0.5, linetype=1, arrow=arrow(length = unit(0.02, "npc"))) +
    geom_text(aes(x=1.2*coord_env[,1], y=1.2*coord_env[,2], label = row.names(coord_env)), size=3) +
    #geom_text(aes(x=1.2*coord_env[,1], y=1.2*coord_env[,2], label = row.names(coord_env)), size=3) +
    xlab(paste("RDA", rda.x)) + ylab(paste("RDA", rda.y)) +
    theme_bw() +
    theme(legend.position="none")
  if(!is.null(xlm) & !is.null(ylm)){
    plotout = plotout + xlim(xlm[1],xlm[2]) + ylim(ylm[1], ylm[2])
  }else{
    if(is.null(xlm) & !is.null(ylm)){
      plotout = plotout + ylim(ylm[1],ylm[2])
    }
    if(!is.null(xlm) & is.null(ylm)){
      plotout = plotout + xlim(xlm[1],xlm[2])
    }
  }
  print(plotout)

}

#-----------------------------------------------------------
# a function to convert VCF to a numberic matrix
vcf_to_nummatrix <- function(vcf){
  require(vcfR)
  out <-
    apply(extract.gt(vcf), 2, function(x){
      c(0,0,1,1,1,2,2)[match(x, c("0/0", "0|0", "0/1", "0|1","1|0", "1/1", "1|1"))]
    })
  return(out)
} # vcf_to_nummatrix end


#-----------------------------------------------------------
# a function to calculate minor allele frequency (MAF)
cal.maf <- function(X){
  out <-
    apply(X,1, function(y){
      freq = sum(y, na.rm = T)/(sum(!is.na(y))*2) # calculate frequency of alternative allele
      return(min(freq, 1- freq)) # get minor allele frequency
    })
  return(out)
} # cal.maf end


#-----------------------------------------------------------
# a function for grouping highly collinear env variables
collinear.clust <- function(X, res = 0.001, hc.method = 'complete', eigen.d = 1){
  require(dendextend)

  # 1. construct distance matrix
  R2.dist <- 1-(cor(X)^2)

  # 2. make a clustering tree
  hc <- hclust(as.dist(R2.dist), method = hc.method)

  dd <- as.dendrogram(hc)

  thres = seq(0, 1, res)
  tmp.save <- list()

  for(i in 1:length(thres)){

    grpindx <- cutree(hc, h = thres[i])
    expvar <- sapply(unique(grpindx), function(x){
      if(sum(grpindx == x) > 1){                       # exlude the clusters having only one variable
        d <- svd(scale(env)[,names(grpindx)[grpindx == x]])$d^2
        return(d[1:eigen.d])
      }else{return(0)}
    })
    tmp.save <- c(tmp.save, list(expvar))

  }
  SST <- sum(svd(X)$d^2)
  SSr <- sapply(tmp.save, function(x){sum(x)})/(SST - sapply(tmp.save, function(x){sum(x)}))
  plot(x = thres, y = SSr, type = "l",
       ylab = "Cluster Index",
       xlab = "Cutoff for Clustering")
  abline(v = thres[which.max(SSr)], lty = 2, col = 2)

  out <-
    list("clusters" = cutree(hc, h = thres[which.max(SSr)]),
         "Cluster_Index" = data.frame("Threshold" = thres, "CI" = SSr))
  return(out)

} # 'collinear.clust' end


#-----------------------------------------------------------
# The function 'plot.genome' is designed to draw ANY parameter across genome locus by locus
# (I will continuously update this function to make it can handle more situations)
# Last update: 2020-06-20
# Arguments:
# 1. value : the parameter that user want to draw on the genome.
# 2. chr: the chromosome number. the length of 'chr' should be equal to 'value'.
# **NOTE: 'chr' should be a numeric vector and the '0' will be ignored
#
# 3. pos: the physical position of markers. the length of 'pos' should be equal to 'value'
# 4. ylab: the label for y axis
# 5. ylim: the limit for y axis
# 6. add.plot: if TRUE, then the new plot will add to the existing plot.
#              But please note that if the number of loci or the physical position of loci is different, the result may be questionable
#              If you really want to put different set of data on a single plot, try to use 'ref.pos' and 'ref.chr' to adjust positions
# **NOTE: When you add plot, to ensure the plot is correctly added, please always draw the plot that has more loci first,
#         and then draw the plot with less data points with 'add.plot' option.
#
# 7. pch: the dot type for drawing points
# 8. lty: the line type for drawing lines
# 9. dot.cex: the size of dots
# 10. col.alph: to adjust the transparency of color
# 11. ref.pos: the physical position of loci used to draw the existing plot. It is used to adjust the positions of loci which you want to add the existing plot. (Also check 'add.plot')
# 12. ref.chr: the chromosome of loci used to draw the existing plot. It is used to adjust the positions of loci which you want to add the existing plot. (Also check 'add.plot')
# 13. add.pos: if TRUE, the physical position label will be added to the x axis
# 14. add.border: If TRUE, dash lines will be added to separate chromosomes
# 15. cm.pos: the position of centromere. The input should be a numeric vector with the length equal to the chromosome number. The order should follow the order of chromosome
# 16. show.yaxis: showing the y axis or not, the default is 'TRUE' -> this can make the use of 'plot.genome' more flexible
# 17. cm.alpha: to adjust the transparency of color of dash lines representing centromeres



plot.genome <- function(value, chr, pos, ylab, show.yaxis = TRUE, ylim = c(0,1),
                        plot.type = c("p","l","h"), color = "black",
                        add.plot = F, pch = 16, lty = 1, dot.cex = 1, col.alph = 0.5,
                        ref.pos, ref.chr, add.pos = F, add.border = F, cm.pos = NULL,
                        cm.alpha = 0.5
){
  if(!"scales" %in% installed.packages()[,1]){install.packages("scales"); library("scales")}else{library("scales")}
  #cm.plot.pos <- NA

  if(add.plot){
    orig.chr <- ref.chr
    if(length(chr) == 0 | length(pos) == 0){return()}
    if(!is.numeric(ref.chr)){
      ref.chr <- match(ref.chr,unique(as.character(orig.chr))) # recode ref.chr as numeric vector
    }
    if(!is.numeric(chr)){
      chr <- match(chr,unique(as.character(orig.chr))) # recode chr as numeric vector
    }
  }else{
    orig.chr <- chr
    if(!is.numeric(chr)){
      chr <- match(chr,unique(as.character(orig.chr))) # recode chr as numeric vector
    }
  }


  if(add.plot){ # if 'add.plot', then adjust the position of values on the plot according to the reference position
    if(all(ref.chr[!is.na(ref.chr)] %in% chr)){ # check if the chromosome number of the current data and reference data are identical
      if(length(pos) == length(ref.pos) & all(pos %in% ref.pos)){
        plotpos <- pos[chr!=0] + c(0,cumsum(tapply(pos[chr!=0], as.factor(chr[chr!=0]), max)) + max(cumsum(tapply(pos[chr!=0], as.factor(chr[chr!=0]), max)))*0.05*c(1:(length(unique(chr[chr!=0])))))[match(chr[chr!=0], unique(chr[chr!=0]))]
      }else{
        plotpos <- pos[chr!=0] + c(0,cumsum(tapply(ref.pos[ref.chr!=0], as.factor(ref.chr[ref.chr!=0]), max)) +
                                     max(cumsum(tapply(ref.pos[ref.chr!=0], as.factor(ref.chr[ref.chr!=0]), max)))*0.05*c(1:(length(unique(ref.chr[ref.chr!=0])))))[match(chr[chr!=0], unique(ref.chr[ref.chr!=0]))]
      }
      if(!is.null(cm.pos)){ # if have the position of centromere -> adjust their coordinates for making a plot
        tmp <- c(cm.pos, 0) + c(0,cumsum(tapply(ref.pos[ref.chr!=0], as.factor(ref.chr[ref.chr!=0]), max)) +
                                  max(cumsum(tapply(ref.pos[ref.chr!=0], as.factor(ref.chr[ref.chr!=0]), max)))*0.05*c(1:(length(unique(ref.chr[ref.chr!=0])))))
        cm.plot.pos <- tmp[-length(tmp)]
      }else{
        cm.plot.pos = NULL
      }
    }else{
      tmp.pos.begin <-
        c(cumsum(tapply(ref.pos[ref.chr!=0], as.factor(ref.chr[ref.chr!=0]), max)) +
            max(cumsum(tapply(ref.pos[ref.chr!=0], as.factor(ref.chr[ref.chr!=0]), max)))*0.05*c(1:(length(unique(ref.chr[ref.chr!=0])))))
      plotpos <- pos[chr!=0] + c(0,tmp.pos.begin)[match(chr[chr!=0], unique(ref.chr[ref.chr!=0]))]
    }

  }else{ # if 'add.plot' is FALSE
    plotpos <- pos[chr!=0] + c(0,cumsum(tapply(pos[chr!=0], as.factor(chr[chr!=0]), max)) + max(cumsum(tapply(pos[chr!=0], as.factor(chr[chr!=0]), max)))*0.05*c(1:(length(unique(chr[chr!=0])))))[match(chr[chr!=0], unique(chr[chr!=0]))]
    if(!is.null(cm.pos)){ # if have the position of centromere -> adjust their coordinates for making a plot
      tmp <- c(cm.pos, 0) + c(0,cumsum(tapply(pos[chr!=0], as.factor(chr[chr!=0]), max)) + max(cumsum(tapply(pos[chr!=0], as.factor(chr[chr!=0]), max)))*0.05*c(1:(length(unique(chr[chr!=0])))))
      cm.plot.pos <- tmp[-length(tmp)]
    }else{
      cm.plot.pos = NULL
    }

    chrlab.pos <- tapply(plotpos, as.factor(chr), function(x){return(mean(c(max(x), min(x))))})
    chrlab <- paste("chr",unique(orig.chr))

    if(add.border &  length(unique(chr)) != 1){
      border.pos <- c(cumsum(tapply(pos[chr!=0], as.factor(chr[chr!=0]), max))[-length(unique(chr))] + max(cumsum(tapply(pos[chr!=0], as.factor(chr[chr!=0]), max)))*0.025*c((1:(length(unique(chr[chr!=0]))-1))*2 -1))
    }
  }

  if(!add.plot){
    par(mgp = c(2.5,1,0))
    if(show.yaxis){yaxtsetting <- "s"}else{yaxtsetting <- "n"} # control the y axis

    if (plot.type  == "p"){
      plot(x = plotpos ,y = value, ylab = ylab, ylim = ylim, yaxt = yaxtsetting, bty = 'n', xaxt = "n", xlab = "", pch = pch, col = alpha(color, alpha = col.alph), type = plot.type, cex = dot.cex)
    }
    if(plot.type == "h"){
      plot(x = plotpos ,y = value, ylab = ylab, ylim = ylim, yaxt = yaxtsetting, bty = 'n', xaxt = "n", xlab = "", col = alpha(color, alpha = col.alph), type = plot.type, lty = lty)
    }
    if (plot.type == "l"){
      plot(1, xlim = c(min(plotpos), max(plotpos)), ylab = ylab, ylim = ylim, yaxt = yaxtsetting, type = 'n',bty = 'n', xaxt = "n", xlab = "", pch = pch, col = alpha(color, alpha = col.alph))
      for (i in sort(unique(chr))) {
        lines(x = plotpos[chr == i], y = value[chr == i], col = alpha(color, alpha = col.alph), lty = lty)
      }
    }
    if(length(unique(chr)) == 1 & !is.null(cm.pos)){
      abline(v = cm.pos, col = alpha("black", alpha = cm.alpha), lwd = 3, lty = 2)
    }else{
      if(!is.null(cm.pos)){
        abline(v = cm.plot.pos, col = alpha("black", alpha = cm.alpha), lwd = 3, lty = 2)
      }
    }

    if(add.border &  length(unique(chr)) != 1){
      abline(v = border.pos, lty = 2)
    }

    if(add.pos & length(unique(chr)) == 1){
      pos.lab <- (round(seq(from = min(pos), to = max(pos), by = diff(range(pos))/10)/10^6))
      axis(side = 1, at = seq(from = min(pos), to = max(pos), by = diff(range(pos))/10),
           labels = pos.lab,line = 0)
      axis(side = 1, at = chrlab.pos, labels = "Physical position (Mb)", tick = F, line = 1.5)
      #axis(side = 3, at = chrlab.pos, labels = chrlab, tick = F, line = 1, cex = 2, font = 2)
      title(main = chrlab)
    }else{
      axis(side = 1, at = chrlab.pos, labels = chrlab, tick = F, line = -1, font = 2)
    }

  }else{

    if (plot.type == "p"){
      points(x = plotpos ,y = value, pch = pch, col = alpha(color, alpha = col.alph), type = plot.type, cex = dot.cex)
    }
    if(plot.type == "h"){
      segments(x0 = plotpos, x1 = plotpos, y0 = min(ylim), y1 = value, col = alpha(color, alpha = col.alph), lty = lty)
    }
    if (plot.type == "l"){

      for (i in sort(unique(chr))) {
        lines(x = plotpos[chr == i], y = value[chr == i], col = alpha(color, alpha = col.alph), lty = lty)
      }
    }
    if(length(unique(chr)) == 1 & !is.null(cm.pos)){
      abline(v = cm.pos, col = alpha("black", alpha = cm.alpha), lwd = 3, lty = 2)
    }else{
      if(!is.null(cm.pos)){
        abline(v = cm.plot.pos, col = alpha("black", alpha = cm.alpha), lwd = 3, lty = 2)
      }
    }

  }

} # plot.genome end


# a function to sort samples according to Q values
# Q: a numeric matrix of ancestry coefficients. Each row represents one individual, and each column represents ancestry coefficients of a ancestral population.
# thres: a threshold to determine if an individual should be considered as admixed or not
sort.admixQ <- function(Q, thres = 0.5){
  Q <- as.matrix(Q)
  nonadmix <- Q[apply(Q, 1, function(x){
    return(any(x >= thres))
  }),]
  admix <- Q[!apply(Q, 1, function(x){
    return(any(x >= thres))
  }),]
  grouping <- apply(nonadmix, 1, which.max)

  for(i in 1:ncol(Q)){

    temp <- nonadmix[grouping == i,]
    sort.temp <- temp[do.call(order,args = list(-temp[,i])),]
    if(i == 1){sort.nonadmix <- sort.temp}else{sort.nonadmix <- rbind(sort.nonadmix, sort.temp)}

  }

  #sort.nonadmix <- nonadmix[do.call(order, args = lapply(1:ncol(nonadmix),function(x){nonadmix[,x]})),]
  sort.admix <- admix[do.call(order, args = c(as.list(as.data.frame(-1*admix)))),]
  return(rbind.data.frame(sort.nonadmix, sort.admix))
} # sort.admixQ end

#----------------------------------------------------------------------------------------------------
# The unPC uses the output of EIGENSOFT. To run unPC, we have to convert the PCA result to the EIGENSOFT format.
# pc: output of `prcomp`
# ind.ID: names of samples
# clusters: labels of samples showing which clusters they belong to.
# file.n: the name of output file
# K: the number of PC dimensions to save in the output file
svd_to_unPCfile <- function(pc, ind.ID, clusters, file.n = "./unPC_input.tsv", K = 10){
  if(!all(names(pc) %in% c("d","u","v"))){stop("Oops! The current version only accepts the output of `svd` function.")}
  eigval <- round(pc$d[1:K]^2, digits = 4)
  pc.sel <- cbind.data.frame(ind.ID,round(pc$u[,1:K], digits = 4), clusters)
  out <- paste(c(paste("eigvals:\t", paste(eigval, collapse = "\t"), "\n", sep = ""),
                 apply(pc.sel, 1, function(x){
                   paste(paste(x, collapse = "\t"), "\n", sep = "")
                 })), collapse = "")
  file.con <- file(file.n)
  writeLines(out, con = file.con)
  close(file.con)
} # svd_to_unPCfile end

#-----------------------------------------------------------------------------------------------------
plot.unPC <- function(unpc.coord, unpc.ratio, habitat, colour = c("green", "white", "deeppink"),
                      thres1 = 0.025, thres2 = 0.025, colres = 5, add.dot = TRUE, add.dash = TRUE, plot.which = "both",
                      add.main = FALSE){
  library(scales)
  library(shape)
  library(rgdal)
  library(raster)
  coord_to_ellipse <- function(x0,y0, x1,y1, res = 0.25, min.r = 0.02){
    midp <- c((x0+x1)/2, (y0+y1)/2)
    xydist <- sqrt((x1-x0)^2 + (y1-y0)^2)
    longr <- xydist/2
    shortr <- max(ifelse(abs(x1-x0) > abs(y1-y0), abs(x1-x0), abs(y1-y0))/40, min.r)
    xyangle <- atan2(y = y1-y0, x = x1-x0)/pi * 180
    return(getellipse(rx = longr, ry = shortr, mid = midp, dr = res, angle = xyangle))
  }
  res = colres
  ellipse.col1 <- grDevices::colorRampPalette(colors = colour)(res)
  unpc.ratio <- scale(unpc.ratio, center = T, scale = T) # new
  tmp.unpc.coord1 <- unpc.coord[order(unpc.ratio, decreasing = FALSE),]
  tmp.unpc.ratio1 <- sort(unpc.ratio, decreasing = FALSE)
  tmp.dens1 <- pt(tmp.unpc.ratio1, df = length(unpc.ratio) - 1)

  ellipse.col2 <- rev(ellipse.col1)
  tmp.unpc.coord2 <- unpc.coord[order(unpc.ratio, decreasing = TRUE),]
  tmp.unpc.ratio2 <- sort(unpc.ratio, decreasing = TRUE)
  tmp.dens2 <- pt(tmp.unpc.ratio2, df = length(unpc.ratio) - 1)


  if(plot.which == "both"){
    par(mfrow = c(1,2), mar = c(0,0,4,0), mgp = c(0.5,0.5,0))

    if(add.main){plot(habitat, main = paste("The Most Different", thres1*100, "%"))}else{plot(habitat, main = "")}
    for(k in 1:nrow(unpc.coord)){
      #if(k >= nrow(unpc.coord)*(1-thres1)){
      if(tmp.dens1[k] >= (1-thres1)){
        tmp = as.vector(t(tmp.unpc.coord1[k,]))
        tmp.ellipse <- coord_to_ellipse(x0 = tmp[1], x1 = tmp[3], y0 = tmp[2], y1 = tmp[4])
        polygon(tmp.ellipse, col = ellipse.col1[min(k%/%(nrow(unpc.coord)/res) +1 , res)], border = NA)
        #polygon(tmp.ellipse, col = alpha(colour = alpha(colour[3], alpha = 0.2*tmp.dens1[k]^2)), border = NA)
      }else{next()}

    } # for k loop end

    if(add.dash){
      for(k in 1:nrow(unpc.coord)){
        #if(k >= nrow(unpc.coord)*(1-thres1)){
        if(tmp.dens1[k] >= (1-thres1)){
          tmp = as.vector(t(tmp.unpc.coord1[k,]))
          segments(x0 = tmp[1], x1 = tmp[3], y0 = tmp[2], y1 = tmp[4], lty = 2, lwd = 0.5)
        }else{next()}
      } # for k loop end
    }
    if(add.dot){
      points(x = c(unpc.coord$x_1,unpc.coord$x_2), y = c(unpc.coord$y_1,unpc.coord$y_2), pch = 16)
    }

    plot(habitat, add = T)


    if(add.main){plot(habitat, main = paste("The Least Different", thres1*100, "%"))}else{plot(habitat, main = "")}
    for(k in 1:nrow(unpc.coord)){
      #if(k >= nrow(unpc.coord)*(1-thres2)){
      if(tmp.dens2[k] <= thres2){
        tmp = as.vector(t(tmp.unpc.coord2[k,]))
        tmp.ellipse <- coord_to_ellipse(x0 = tmp[1], x1 = tmp[3], y0 = tmp[2], y1 = tmp[4])
        #polygon(tmp.ellipse, col = ellipse.col2[k], border = NA)
        polygon(tmp.ellipse, col = ellipse.col2[min(k%/%(nrow(unpc.coord)/res) +1 , res)], border = NA)
      }else{next()}

    } # for k loop end
    if(add.dash){
      for(k in 1:nrow(unpc.coord)){
        #if(k >= nrow(unpc.coord)*(1-thres2)){
        if(tmp.dens2[k] <= thres2){
          tmp = as.vector(t(tmp.unpc.coord2[k,]))
          segments(x0 = tmp[1], x1 = tmp[3], y0 = tmp[2], y1 = tmp[4], lty = 2, lwd = 0.5)
        }else{next()}
      } # for k loop end
    }
    if(add.dot){
      points(x = c(unpc.coord$x_1,unpc.coord$x_2), y = c(unpc.coord$y_1,unpc.coord$y_2), pch = 16)
    }

    plot(habitat, add = T)
  }


  if(plot.which == "top"){

    if(add.main){plot(habitat, main = paste("The Most Different", thres1*100, "%"))}else{plot(habitat, main = "")}
    for(k in 1:nrow(unpc.coord)){
      #if(k >= nrow(unpc.coord)*(1-thres1)){
      if(tmp.dens1[k] >= (1-thres1)){
        tmp = as.vector(t(tmp.unpc.coord1[k,]))
        tmp.ellipse <- coord_to_ellipse(x0 = tmp[1], x1 = tmp[3], y0 = tmp[2], y1 = tmp[4])
        polygon(tmp.ellipse, col = ellipse.col1[min(k%/%(nrow(unpc.coord)/res) +1 , res)], border = NA)
        #polygon(tmp.ellipse, col = alpha(colour = alpha(colour[3], alpha = 0.2*tmp.dens1[k]^2)), border = NA)
      }else{next()}

    } # for k loop end

    if(add.dash){
      for(k in 1:nrow(unpc.coord)){
        #if(k >= nrow(unpc.coord)*(1-thres1)){
        if(tmp.dens1[k] >= (1-thres1)){
          tmp = as.vector(t(tmp.unpc.coord1[k,]))
          segments(x0 = tmp[1], x1 = tmp[3], y0 = tmp[2], y1 = tmp[4], lty = 2, lwd = 0.5)
        }else{next()}
      } # for k loop end
    }
    if(add.dot){
      points(x = c(unpc.coord$x_1,unpc.coord$x_2), y = c(unpc.coord$y_1,unpc.coord$y_2), pch = 16)
    }

    plot(habitat, add = T)
  }
  if(plot.which == "least"){
    if(add.main){plot(habitat, main = paste("The Least Different", thres1*100, "%"))}else{plot(habitat, main = "")}
    for(k in 1:nrow(unpc.coord)){
      #if(k >= nrow(unpc.coord)*(1-thres2)){
      if(tmp.dens2[k] <= thres2){
        tmp = as.vector(t(tmp.unpc.coord2[k,]))
        tmp.ellipse <- coord_to_ellipse(x0 = tmp[1], x1 = tmp[3], y0 = tmp[2], y1 = tmp[4])
        #polygon(tmp.ellipse, col = ellipse.col2[k], border = NA)
        polygon(tmp.ellipse, col = ellipse.col2[min(k%/%(nrow(unpc.coord)/res) +1 , res)], border = NA)
      }else{next()}

    } # for k loop end
    if(add.dash){
      for(k in 1:nrow(unpc.coord)){
        #if(k >= nrow(unpc.coord)*(1-thres2)){
        if(tmp.dens2[k] <= thres2){
          tmp = as.vector(t(tmp.unpc.coord2[k,]))
          segments(x0 = tmp[1], x1 = tmp[3], y0 = tmp[2], y1 = tmp[4], lty = 2, lwd = 0.5)
        }else{next()}
      } # for k loop end
    }
    if(add.dot){
      points(x = c(unpc.coord$x_1,unpc.coord$x_2), y = c(unpc.coord$y_1,unpc.coord$y_2), pch = 16)
    }
    plot(habitat, add = T)
  }
} # plot.unPC end

#------------------------------------------------------------------------------------------
# vcf_to_baypass_v2 is used to prepare the genotypic data for BAYPASS on our server
#
vcf_to_baypass_v2 <- function(vcf, pop, out = "./BayPass_genotyping_input.alct", vcftools = "vcftools"){

  read.vcf.myver <- function(filename){
    # Version 1.1
    # Add the column names to the 'vcf.gt'
    # Version 1.1.1  2019.06.20
    # make the class of 'gt' be 'matrix'
    Ln <- 0
    go <- TRUE
    while (go == TRUE) {
      Ln = Ln + 1
      go <- substr(readLines(filename, n = Ln)[Ln], 1 ,1 ) == "#"

    } # while loop end

    vcf.header <- readLines(filename, n = Ln -1 )
    tempheader <- strsplit(vcf.header[length(vcf.header)], "\t")[[1]]
    vcf <- read.table(file = filename, header = F, sep = "\t", skip = Ln-1, stringsAsFactors = F)
    vcf.info <- vcf[,1:9]
    vcf.gt <-vcf[,-c(1:9)]
    colnames(vcf.info) <- tempheader[1:9]
    colnames(vcf.gt) <- tempheader[-(1:9)]
    vcf.header <- vcf.header[-length(vcf.header)]

    return(list(header = vcf.header,info = vcf.info,gt = as.matrix(vcf.gt)))

  } # read.vcf.myver end
  write.vcf.myver <- function(vcf, out){
    # version 1.02
    # Update in ver 1.01: the 'vcf$info$POS' was change to 'vcf$info[,2]' to prevent the problem with '$' operator, which could not used when the data is 'atomatic' type
    # Updata in ver 1.02: By consider user may add or discard individuals when sorting vcf, I include a function to modify header
    if(is.integer(vcf$info[,2])){vcf$info[,2] <- as.character(vcf$info[,2])}

    vcf$header <- c(vcf$header,paste(c(colnames(vcf$info), colnames(vcf$gt)), collapse = "\t"))
    fileConn<-file(out)
    writeLines(c(vcf$header,apply(cbind.data.frame(vcf$info,vcf$gt), 1, function(x){paste(x, collapse = "\t")})), fileConn)
    close(fileConn)
  } # write.vcf.myver end


  tmp <- read.vcf.myver(vcf)
  if(length(pop) != ncol(tmp$gt)){stop("The length of 'pop' is not equal to the total number of samples in the VCF file.")}

  upop <- unique(pop)
  tmpvcfgz <- paste("pop_",upop,".vcf", sep = "")
  baypass_out <- matrix(0, nrow = nrow(tmp$info), ncol = 2 * length(upop))
  for(i in 1: length(upop)){
    cat(paste("Processing population", upop[i]))
    tmpout <- tmp
    tmpout$gt <- tmpout$gt[,c(pop == upop[i])]
    write.vcf.myver(tmpout, tmpvcfgz[i])
    system(paste("bgzip -c",tmpvcfgz[i],"> temp.vcf.gz"))
    system("vcftools --gzvcf temp.vcf.gz --counts2 --out tmp_vcftobaypass")
    tmpac <- read.table("./tmp_vcftobaypass.frq.count", row.names = NULL, header = F, skip = 1)
    n = 1 + (i-1)*2
    baypass_out[,c(n, n+1)] <- as.matrix(tmpac[,c(5,6)])

    file.remove(tmpvcfgz[i])
    file.remove("./temp.vcf.gz")
    file.remove("./tmp_vcftobaypass.frq.count")
  } # for i loop end
  write.table(baypass_out, file = out, row.names = F, col.names = F, sep = " ", quote = F)
} # vcf_to_baypass end


# search_gene_anno
# this function is used to search gene annotations that are close to the location of given loci
# Argument:
# 1. snp.pos: a numeric matrix with two columns. The first column is the chromosome number of loci. The second column is the physical position of loci.
# 2. gene.pos: a data.frame with four columns. The first column is the IDs of genes. The second column is the chromosome number of genes
#
search_gene_anno <- function(snp.pos, gene.pos, search.bp = 10000){
  if(any(gene.pos[,3] > gene.pos[,4])){stop("Please make sure the start of gene is smaller than the end")}
  find.gene <- function(sp,gp, sbp){
    #Argument explanation:
    #  sp: [SNP chr, SNP pos]
    #  gp: [Gene name, Gene chr, Gene start, Gene end]
    #  sbp: range of base pairs to search
    sel.g <- gp[(as.character(gp[,2]) == as.character(sp[1])) &
                  (as.numeric(sp[2]) >= (gp[,3]-sbp) & as.numeric(sp[2]) <= (gp[,4]+sbp)) # expand the start and end of gene by the given range -> extract genes if SNPs locate in the range of (gene + 2*sbp)
                ,1] # return the gene name only
    if(length(sel.g) == 0){
      return(NA)
    }else{
      return(as.character(sel.g))
    }

  }
  out <-
    apply(snp.pos,1, function(x){
      paste(find.gene(sp = x, gp = gene.pos, sbp = search.bp),collapse = ";") # apply the function to the whole data frame -> the extract gene names will collapse into a string separated by ';'
    })
  return(out)
}

# search_snp_by_gene
# this funciton is used to search SNPs within and nearby given genes
# 1. gene.pos: a data.frame with four columns. The first column is the IDs of genes. The second column is the chromosome number of genes
# 2. snp.pos: a data.frame with two columns. The first column is the chromosome number of loci. The second column is the physical position of loci.
# 3. search.bp: the range to search
search_snp_by_gene <- function(gene.pos, snp.pos, search.bp){
  find.snp <- function(gp,sp, sbp){
    #Argument explanation:
    #  sp: [SNP chr, SNP pos]
    #  gp: [Gene name, Gene chr, Gene start, Gene end]
    #  sbp: range of base pairs to search
    sel.snp <- sp[(as.character(sp[,1]) == as.character(gp[2])) &
                    (as.numeric(sp[,2]) >= (as.numeric(gp[3])-sbp) & as.numeric(sp[,2]) <= (as.numeric(gp[4])+sbp)) # expand the start and end of gene by the given range -> extract genes if SNPs locate in the range of (gene + 2*sbp)
                  ,]
    sel.snp <- apply(sel.snp,1,function(x){paste(x , collapse = "_")})
    if(length(sel.snp) == 0){
      return(NA)
    }else{
      return(as.character(sel.snp))
    }

  }
  out <-
    apply(gene.pos,1, function(x){
      paste(find.snp(sp = snp.pos, gp = x, sbp = search.bp),collapse = ";") # apply the function to the whole data frame -> the extract gene names will collapse into a string separated by ';'
    })

  return(out)
} # search_snp_by_gene end
