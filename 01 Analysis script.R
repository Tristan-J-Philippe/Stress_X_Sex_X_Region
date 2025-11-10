#title: "Stress_X_Sex_X_Region data analysis"
#author: "Tristan P"
#date: "October 11, 2017"

#Purpose: Perform statistical analyses for Stress_X_Sex_X_Region. This script is specific to the raphe nucleus, but can be used for any region.



#Housekeeping:
library(limma)
library(tidyverse)
library(dplyr)
setwd("C:/Documents/University/PhDNSc Project/Results/6 SexXStress RNA seq/Raphe analysis") #!!!!Make sure to change the setwd.

#dat<-read.csv("Counts.csv", header=T, row.names=1) load data or use reading .counts.genes and combining them below
des<-read.csv("Design table.csv", header = TRUE, row.names = 1)
#Reading .counts.genes and combining them
#******Make sure the samples in the design table are in alphabetical order***
#Read the files
sample <- list.files(pattern="*.counts.genes")
dat <- data.frame(
  lapply(setNames(sample, make.names(gsub("*.counts.genes", "", sample))), 
         read.table), row.names = 1)
#Check number of columns
ncol(dat)
nrow(des)
selectcol <- seq(1,ncol(dat),2)
dat <- dat[,c(selectcol)]
#Checking row and col names of dat and des to make sure they match
colnames(dat)
rownames(des)
#Fix the colnames to match the Design table
colnames(dat) <- rownames(des)


#Fixing the order; R=Repeat, N=Naive, A=Acute, M=Male, F=Female
NAR.order <- factor(des$Stress, levels = c("N", "A", "R"))
des <- des[order(NAR.order),]
des <- des[order(des$Sex),]
data <- t(dat)
data <- data[match(rownames(des), rownames(data)),]
data <- t(data)
dat <- data
write.csv(dat, "Data.csv")
dm<-model.matrix(data=des, ~ Sex*Stress)


# remove all-zero rows (>3000) and "no_feature" etc

length(which(rowSums(dat) == 5*ncol(dat)))
dat<-t(subset(t(dat), select = rowSums(dat) > 5*ncol(dat)))
dat<-dat[!rownames(dat) %in% c("no_feature", "ambiguous"),]
expressedgenes <-hist(rowSums(log2(dat + 1)))
dev.copy(pdf, 'expressed_genes.pdf')
dev.off()
dev.copy(jpeg, 'expressed_genes.jpeg')
dev.off()


#Basic heatmap

library(lattice)
heatmap <-heatmap(cor(dat), Colv=NA, Rowv=NA, symm = T,main="Sample correlations")
levelplot((cor(dat)), col.regions=heat.colors)
dev.copy(pdf, 'heatmap.pdf')
dev.off()
dev.copy(jpeg, 'heatmap.jpeg')
dev.off()


#PCA (mostly check batches)

#Scale
Scdat <- t(scale(t(dat)))
#Use SVD
svd.dat <- svd(Scdat)
#Plot
barplot(svd.dat$d^2/sum(svd.dat$d^2), main = "Variance explained by Principle components", xlab = "Principal Components", ylab = "Percent Variance explained")
dev.copy(pdf, 'PCA-principle components.pdf')
dev.off()
#Percent of variance explained
svd.dat$d^2/sum(svd.dat$d^2)*100
#Extracting $v and merging with des
pcs <- data.frame(svd.dat$v)
pcs <- cbind(des, pcs)
#plot PCs up to 5
plot(pcs[ , c("Sex", "Stress", "sequence.date","X1", "X2", "X3", "X4", "X5")], pch = 19, cex = 0.8, col = des$Sex)
dev.copy(pdf, 'PCA-Sex.pdf')
dev.off()
dev.copy(jpeg, 'PCA-Sex.jpeg')
dev.off()
plot(pcs[ , c("Sex", "Stress", "sequence.date","X1", "X2", "X3", "X4", "X5")], pch = 19, cex = 0.8, col = des$Stress)
dev.copy(pdf, 'PCA-Stress.pdf')
dev.off()
dev.copy(jpeg, 'PCA-Stress.jpeg')
dev.off()
plot(pcs[ , c("Sex", "Stress", "sequence.date","X1", "X2", "X3", "X4", "X5")], pch = 19, cex = 0.8, col = des$sequence.date)
dev.copy(pdf, 'PCA-Batch.pdf')
dev.off()
dev.copy(jpeg, 'PCA-Batch.jpeg')
dev.off()

#Lets plot X1 vs X2 to see how the samples cluster.
#Colour them based on sex
plot(pcs[, c("X1", "X2")], bg = des$Sex, pch = 21, cex = 1.5)
legend(x = -0.5, y = .3, legend = as.character(unique(des$Sex)), pch=21)
text(pcs$X1, pcs$X2, row.names(des), cex = 0.6, pos = 2)

#Colour them based on Stress
plot(pcs[, c("X1", "X2")], bg = des$Stress, pch = 21, cex = 1.5)
legend(x = -0.5, y = .3, legend = as.character(unique(des$Stress)), pch=21)
text(pcs$X1, pcs$X2, row.names(des), cex = 0.6, pos = 2)

#Colour them based on Batch
plot(pcs[, c("X1", "X2")], bg = des$sequence.date, pch = 21, cex = 1.5)
legend(x = -0.5, y = .3, legend = as.character(unique(des$sequence.date)), pch=21)
text(pcs$X1, pcs$X2, row.names(des), cex = 0.6, pos = 2)


#% variance explained by batch

#Checking batch effects with the first 10 PCs
lm_batch <- lm(cbind(X1, X2, X3, X4, X5, X6, X7, X8, X9, X10) ~ sequence.date, pcs)
#Saving the summaries
summary <- summary(lm_batch)

#Extracting the adjusted R squared
Rsqr <- data.frame(c(summary$`Response X1`$adj.r.squared, summary$`Response X2`$adj.r.squared, summary$`Response X3`$adj.r.squared, summary$`Response X4`$adj.r.squared, summary$`Response X5`$adj.r.squared, summary$`Response X6`$adj.r.squared, summary$`Response X7`$adj.r.squared, summary$`Response X8`$adj.r.squared, summary$`Response X9`$adj.r.squared, summary$`Response X10`$adj.r.squared))
colnames(Rsqr) <- ("R.squared")
Rsqr <- Rsqr %>% rownames_to_column("PC")
#Specify that PC is a factor so, ggplot puts the PCs in the order presented.
Rsqr$PC <- factor(Rsqr$PC, as.character(Rsqr$PC))
#Check Rsqr
Rsqr
#Thought I would do this with ggplot2 for some variety.
ggplot(data = Rsqr, aes(x = PC, y = R.squared)) +
  geom_bar(stat="identity") +
  ggtitle("Regression of Batch and Principal Components") +
  theme(plot.title = element_text(hjust = 0.5))
dev.copy(pdf, 'PCA-Batcheffect.pdf')
dev.off()
dev.copy(jpeg, 'PCA-Batcheffect.jpeg')
dev.off()


#% variance explained by Sex

#Checking batch effects with the first 10 PCs
lm_batch <- lm(cbind(X1, X2, X3, X4, X5, X6, X7, X8, X9, X10) ~ Sex, pcs)
#Saving the summaries
summary <- summary(lm_batch)

#Extracting the adjusted R squared
Rsqr <- data.frame(c(summary$`Response X1`$adj.r.squared, summary$`Response X2`$adj.r.squared, summary$`Response X3`$adj.r.squared, summary$`Response X4`$adj.r.squared, summary$`Response X5`$adj.r.squared, summary$`Response X6`$adj.r.squared, summary$`Response X7`$adj.r.squared, summary$`Response X8`$adj.r.squared, summary$`Response X9`$adj.r.squared, summary$`Response X10`$adj.r.squared))
colnames(Rsqr) <- ("R.squared")
Rsqr <- Rsqr %>% rownames_to_column("PC")
#Specify that PC is a factor so, ggplot puts the PCs in the order presented.
Rsqr$PC <- factor(Rsqr$PC, as.character(Rsqr$PC))
#Check Rsqr
Rsqr
#Thought I would do this with ggplot2 for some variety.
ggplot(data = Rsqr, aes(x = PC, y = R.squared)) +
  geom_bar(stat="identity") +
  ggtitle("Regression of Sex and Principal Components") +
  theme(plot.title = element_text(hjust = 0.5))
dev.copy(pdf, 'PCA-Sexeffect.pdf')
dev.off()
dev.copy(jpeg, 'PCA-Sexeffect.jpeg')
dev.off()


#% variance explained by Stress

#Checking batch effects with the first 10 PCs
lm_batch <- lm(cbind(X1, X2, X3, X4, X5, X6, X7, X8, X9, X10) ~ Stress, pcs)
#Saving the summaries
summary <- summary(lm_batch)

#Extracting the adjusted R squared
Rsqr <- data.frame(c(summary$`Response X1`$adj.r.squared, summary$`Response X2`$adj.r.squared, summary$`Response X3`$adj.r.squared, summary$`Response X4`$adj.r.squared, summary$`Response X5`$adj.r.squared, summary$`Response X6`$adj.r.squared, summary$`Response X7`$adj.r.squared, summary$`Response X8`$adj.r.squared, summary$`Response X9`$adj.r.squared, summary$`Response X10`$adj.r.squared))
colnames(Rsqr) <- ("R.squared")
Rsqr <- Rsqr %>% rownames_to_column("PC")
#Specify that PC is a factor so, ggplot puts the PCs in the order presented.
Rsqr$PC <- factor(Rsqr$PC, as.character(Rsqr$PC))
#Check Rsqr
Rsqr
#Thought I would do this with ggplot2 for some variety.
ggplot(data = Rsqr, aes(x = PC, y = R.squared)) +
  geom_bar(stat="identity") +
  ggtitle("Regression of Stress and Principal Components") +
  theme(plot.title = element_text(hjust = 0.5))
dev.copy(pdf, 'PCA-Stresseffect.pdf')
dev.off()
dev.copy(jpeg, 'PCA-Stresseffect.jpeg')
dev.off()



#Main effects of Stress and Sex and their interaction.

#Factors:
SS=factor(paste(des$Sex, des$Stress, sep="."))
B = factor(paste(des$sequence.date))
Maindm<- model.matrix(~0 + SS + B)
rownames(Maindm) <- rownames(des)
#colnames(Maindm)<-c(levels(SS), as.character(levels(B)))
Maincm<-makeContrasts(levels=Maindm,  Sex=(SSF.N+SSF.R+SSF.A)-(SSM.N+SSM.R+SSM.A),  Stress=((SSF.R+SSM.R)-(SSF.A+SSM.A))-((SSF.R+SSM.R)-(SSF.N+SSM.N)),
                      Interaction=(SSM.A-SSM.N)-(SSF.A-SSF.N)-(SSM.R-SSM.A)-(SSF.R-SSF.A))
vdat <- voom(dat, design = Maindm)
vdatweights <- data.frame(vdat)
write.csv(vdat, "vData.csv")

Mainf<-lmFit(vdat, Maindm, weights=vdat$weights)
Mainf<-contrasts.fit(Mainf, Maincm)
Mainf<-eBayes(Mainf)

cutoff = 1
#Small function to extract coefficients (and save as csv) and display a p value distribution
#Fill in coef = whatever the coefficient is
limma_fun1 <- function(coef){
  df.1a <- topTable(Mainf, coef = coef, p.value=cutoff, n=nrow(vdat))
  df.1a <- df.1a[order(row.names(df.1a)), ]
  write.csv(df.1a, file = paste("Spreadsheet ", coef, " uncorrected.csv", sep = ""))
  assign(c(paste("Main.", coef, sep = "")), df.1a, envir = .GlobalEnv) #Save in Global environment
  
  Hist.1b <- hist(topTable(Mainf, coef = coef, number = 100000)[,"P.Value"], main = coef, ylab = "Number of genes", xlab = "P value", ylim = range(0,2500))
  dev.copy(pdf, file = paste("Pval frequency distribution ", coef, ".pdf", sep = ""))
  dev.off()
  dev.copy(jpeg, file = paste("Pval frequency distribution ", coef, ".jpeg", sep = ""))
  dev.off() 
}

limma_fun1(coef = "Sex")
limma_fun1(coef = "Stress")
limma_fun1(coef = "Interaction")


#Variance explained by Sex, Stress or unexplained by model

library(variancePartition)
form <- ~ (1|Stress:Sex) + (1|Stress) + (1|Sex)
Variance <- fitExtractVarPartModel(vdat, form, des)
Var <- data.frame(Variance)
colnames(Var)[names(Var) == "Stress.Sex"] <- "Interaction"
write.csv(rbind(Var, colMeans(Var)), "Percent Variance.csv")
colMeans(Var)

plotVarPart(Var)
dev.copy(pdf, 'Percent Variance Violin.pdf')
dev.off()
dev.copy(jpeg, 'Percent Variance Violin.jpeg')
dev.off()

Var$Residuals <- NULL
barplot(height = colMeans(Var), ylab = "Percent of Variance", las=2)
dev.copy(pdf, 'Percent Variance Barplot.pdf')
dev.off()
dev.copy(jpeg, 'Percent Variance Barplot.jpeg')
dev.off()


#Check effects of sex hormones

Fdes <- data.frame(t(subset(t(des), select = rownames(des) %in% rownames(des[des$Sex %in% "F",]))))
Mdes <- data.frame(t(subset(t(des), select = rownames(des) %in% rownames(des[des$Sex %in% "M",]))))

tdat <- t(dat)
Fdat <- t(subset(tdat, rownames(tdat) %in% rownames(Fdes)))
Mdat <- t(subset(tdat, rownames(tdat) %in% rownames(Mdes)))

#For Males
MHorm <- as.numeric(as.character(Mdes$Sexhormone))
#Making the dm
MHormdm <- model.matrix(~MHorm)
rownames(MHormdm) <- rownames(Mdes)
#Normalizing the data with voom
vMdat <- voom(Mdat, design = MHormdm)

cMHorm <- lmFit(vMdat, MHormdm, weights=vMdat$weights)
ecMHorm <- eBayes(cMHorm)

cutoff = 1
MHorm <- topTable(ecMHorm, coef = "MHorm", p.value=cutoff, n= nrow(vMdat))
MHorm <-MHorm[order(row.names(MHorm)),]
write.csv(MHorm, file = "Spreadsheet MHorm.csv")
HistMHorm <- hist(topTable(ecMHorm, coef = "MHorm", number=100000)[,"P.Value"], main="Male Hormone")
dev.copy(pdf, "Pval frequency distribution MHorm.pdf")
dev.off()
dev.copy(jpeg, "Pval frequency distribution MHorm.jpeg")
dev.off()

#For females
FHorm <- as.numeric(as.character(Fdes$Sexhormone))
#Making the dm
FHormdm <- model.matrix(~FHorm)
rownames(FHormdm) <- rownames(Fdes)
#Normalizing the data with voom
vFdat <- voom(Fdat, design = FHormdm)

cFHorm <- lmFit(vFdat, FHormdm, weights=vFdat$weights)
ecFHorm <- eBayes(cFHorm)

cutoff = 1
FHorm <- topTable(ecFHorm, coef = "FHorm", p.value=cutoff, n= nrow(vFdat))
FHorm <-FHorm[order(row.names(FHorm)),]
write.csv(FHorm, file = "Spreadsheet FHorm.csv")
HistFHorm <- hist(topTable(ecFHorm, coef = "FHorm", number=100000)[,"P.Value"], main="Female Hormone")
dev.copy(pdf, "Pval frequency distribution FHorm.pdf")
dev.off()
dev.copy(jpeg, "Pval frequency distribution FHorm.jpeg")
dev.off()

#For females CYCLE**
FCycle = factor(paste(Fdes$Cycle))
FCycledm <- model.matrix(~0 + FCycle)
rownames(FCycledm) <- rownames(Fdes)
FCyclecm<-makeContrasts(levels=FCycledm,  FCycle=(FCycleD+FCycleP)-(FCycleE+FCycleM))


#Normalizing the data with voom
vFdat <- voom(Fdat, design = FCycledm)

fCyc <- lmFit(vFdat, FCycledm, weights=vFdat$weights)
fCCyc <- contrasts.fit(fCyc, FCyclecm)
efCCyc<-eBayes(fCCyc)

cutoff = 1
FCyc <- topTable(efCCyc, coef = "FCycle", p.value=cutoff, n= nrow(vFdat))
FCyc <-FCyc[order(row.names(FCyc)),]
write.csv(FCyc, file = "Spreadsheet Cycle.csv")
HistFCyc <- hist(topTable(efCCyc, coef = "FCycle", number=100000)[,"P.Value"], main="Female Cycle")
dev.copy(pdf, "Pval frequency distribution Cycle.pdf")
dev.off()
dev.copy(jpeg, "Pval frequency distribution Cycle.jpeg")
dev.off()



#Individual contrasts to be used next step

library(circlize)
library(ComplexHeatmap)
library(tidyverse)
library(dplyr)
library(KEGGREST)
library(gageData)
library(gage)
library(org.Rn.eg.db)
data(kegg.sets.rn) # dowload the rat KEGG set
data(sigmet.idx.rn)
kegg.sets.rn = kegg.sets.rn[sigmet.idx.rn] 
Cat.search <- read.csv("Category search.csv")
SSdes <- data.frame(subset(des, select = c("Sex", "Stress")))

Postcm<-makeContrasts(levels=Maindm, MNvMA=SSM.N-SSM.A, MRvMA=SSM.R-SSM.A, MRvMN=SSM.R-SSM.N, FNvFA=SSF.N-SSF.A, FRvFA=SSF.R-SSF.A, FRvFN=SSF.R-SSF.N, FNvMN=SSF.N-SSM.N, FAvMA=SSF.A-SSM.A, FRvMR=SSF.R-SSM.R)
Postf<-lmFit(vdat, Maindm, weights=vdat$weights)
Postf<-contrasts.fit(Postf, Postcm)
Postf<-eBayes(Postf)

FDRcutoff = 0.15 #Set FDR cut off
#Small function to extract coefficients (and save as csv) and display a p value distribution
#Fill in coef = whatever the coefficient is, returns toptable results, p value frequency distribution, heatmpa
limma_fun2 <- function(coef){
  df.1a <- topTable(Postf, coef = coef, p.value=1, n=nrow(vdat))
  df.1a <- df.1a[order(row.names(df.1a)), ]
  write.csv(df.1a, file = paste("Spreadsheet Post ", coef, " uncorrected.csv", sep = ""))
  assign(c(paste("Post.", coef, sep = "")), df.1a, envir = .GlobalEnv) #Save in Global environment
  
  Hist.1b <- hist(topTable(Postf, coef = coef, number = 100000)[,"P.Value"], main = coef, ylab = "Number of genes", xlab = "P value")
  dev.copy(pdf, file = paste("P Value frequency distribution Post ", coef, ".pdf", sep = ""))
  dev.off()
  dev.copy(jpeg, file = paste("P Value frequency distribution Post ", coef, ".jpeg", sep = ""))
  dev.off() 
  
  df.1b <- subset(df.1a, adj.P.Val<FDRcutoff) #Apply cut off
  df.1c <- subset(vdatweights, rownames(vdatweights) %in% rownames(df.1b)) #extract data
  if(nrow(df.1c)<2){print("No DEGs")}else{
    
    
    #Heatmap
    Sc <- t(scale(t(df.1c))) #scale data
    htg <- Heatmap(Sc,
                   heatmap_legend_param = list(title = "Legend"), column_title = coef,
                   row_title = "Differentially Expresssed Genes",
                   cluster_rows = TRUE, cluster_columns = FALSE,
                   show_column_names = TRUE, show_row_names = FALSE,
                   col = colorRamp2(c(-4, 0, 4), c("blue","black", "yellow")),
                   top_annotation = HeatmapAnnotation(Sex = SSdes$Sex, Stress = SSdes$Stress, col = list(Sex = c("F" = "deeppink", "M" = "Blue"), Stress = c("N" = "green", "A" = "red","R" = "yellow")))
    ) #Heatmap specifics order rows
    draw(htg)
    if(nrow(Sc)>50){
      pdf(file=paste("Heatmap 'relative' ", coef, ".pdf", sep = ""), width=7, height=as.numeric((7/958*70) + (7/958*45) + ((7/958*2)*1*as.numeric(nrow(Sc))))
      )
      draw(htg)
      dev.off()
      
      jpeg(file=paste("Heatmap 'relative' ", coef, ".jpeg", sep = ""), width=480, height=as.numeric(36+26+(1*as.numeric(nrow(Sc))))
      )
      draw(htg)
      dev.off()
    }
    else{
      pdf(file=paste("Heatmap 'relative' ", coef, ".pdf", sep = "")
      )
      draw(htg)
      dev.off()
      
      jpeg(file=paste("Heatmap 'relative' ", coef, ".jpeg", sep = "")
      )
      draw(htg)
      dev.off() 
    }
    pdf(file=paste("Heatmap same-size ", coef, ".pdf", sep = "")
    )
    draw(htg)
    dev.off()
    
    jpeg(file=paste("Heatmap same-size ", coef, ".jpeg", sep = "")
    )
    draw(htg)
    dev.off()
    
    # You can feed KEGG  logFC or p values so it can rank them.
    df.1d <- df.1b %>% rownames_to_column("gene")
    df.1d$abs <- abs(df.1b[,1])
    df.1d <- df.1d %>%
      dplyr::select(gene, abs) %>%
      arrange(desc(abs)) %>%
      column_to_rownames("gene") 
    
    #Extract ontological information from KEGG database
    df.1d$entrezid = mapIds(org.Rn.eg.db,
                            keys=row.names(df.1d), 
                            column="ENTREZID",
                            keytype="SYMBOL",
                            multiVals="first")
    df.1d <- df.1d[complete.cases(df.1d),]
    df.1d <- df.1d %>%
      rownames_to_column("gene") %>%
      dplyr::select(entrezid, abs) %>%
      column_to_rownames("entrezid")
    
    KEGG <- gage(df.1d, gsets=kegg.sets.rn, same.dir = TRUE)
    lapply(KEGG, head, n = 30)
    KEGG.Res <- rbind(data.frame(KEGG$greater), data.frame(KEGG$less))
    KEGG.Res <- KEGG.Res[complete.cases(KEGG.Res),]
    if(nrow(KEGG.Res)<1){print("No Pathway")}else{
      write.csv(KEGG.Res, file=paste("Kegg log ", coef, ".csv", sep = ""))
    }
  }}

limma_fun2(coef = "FNvMN")
limma_fun2(coef = "FAvMA")
limma_fun2(coef = "FRvMR")
limma_fun2(coef = "MNvMA")
limma_fun2(coef = "MRvMA")
limma_fun2(coef = "MRvMN")
limma_fun2(coef = "FNvFA")
limma_fun2(coef = "FRvFA")
limma_fun2(coef = "FRvFN")



#Sort data based on expected pattern (aka template matching)
##Set up

#cutoff value can be changes as required
cutoff <- 0.05

#needed further down
vdatweMights <- data.frame(vdat)

#pvalues from extracted comparisons after applying top table and sorting alphabetically into one sheet.
pvalues <- data.frame(Post.MNvMA$P.Value, Post.MRvMA$P.Value, Post.MRvMN$P.Value, Post.FNvFA$P.Value, Post.FRvFA$P.Value, Post.FRvFN$P.Value, Post.FNvMN$P.Value, Post.FAvMA$P.Value, Post.FRvMR$P.Value)
rownames(pvalues) <- rownames(Post.MNvMA)
pvalues <- t(pvalues)
write.csv(pvalues, file = "pvalues to check.csv")

#Extracting only male or only female values from Maindm, and making a transposed dataframe from it. Extracting the 0s and 1s from this will give you the templates to which you match your samples. 
Male <- data.frame(t(subset(t(Maindm), select = colnames(t(Maindm)) %in% rownames(des[des$Sex %in% "M",]))))
Female <- data.frame(t(subset(t(Maindm), select = colnames(t(Maindm)) %in% rownames(des[des$Sex %in% "F",]))))
#Templates
MRecover <- Male$SSM.A
MRestraint <- Male$SSM.N
MRepeat <- Male$SSM.R
FRecover <- Female$SSF.A
FRestraint <- Female$SSF.N
FRepeat <- Female$SSF.R

#cor.test for df
cor.testdf <- function(x, Template)
{k<-cor.test(x,Template)$p.value}

#Small function to make sure the sorted data matches the desired template. Enter TM (sorted data), Sex ("M" or "F"), Template (as above)
Cor.fun <- function(TM, Sx, Template){
  nameTM <- deparse(substitute(TM))
  TM <- data.frame(TM)
  assign(c(paste(nameTM)), TM, envir = .GlobalEnv) #Save in Global environment
  TM.dat <- subset(vdatweights, rownames(vdatweights) %in% rownames(TM)) #Extract data
  TM.dat <- TM.dat[order(rownames(TM.dat)),]
  TM.datsub <- data.frame(TM.dat[,c(colnames(TM.dat) %in% rownames(des[des$Sex %in% Sx,]))]) #Only keep data from M or F
  Correlation <- apply(TM.datsub, 1, cor.testdf, Template)#Run correlation
  Correlation <- data.frame(Correlation)
  Cor.Hist <- hist(Correlation$Correlation, main = nameTM)
  dev.copy(pdf, paste("P Value distrubiton correlation", nameTM, ".pdf"))
  dev.off()
  dev.copy(jpeg, paste("P Value distrubiton correlation", nameTM, ".jpeg"))
  dev.off()  
}


##Sorting

TM.MRepeat <- sort(pvalues[2, pvalues[2,]<cutoff & pvalues[3,]<cutoff & pvalues[1,]>cutoff])
Cor.fun(TM = TM.MRepeat, Sx = "M", Template = MRepeat)

TM.FRepeat <- sort(pvalues[5, pvalues[5,]<cutoff & pvalues[6,]<cutoff & pvalues[4,]>cutoff])
Cor.fun(TM = TM.FRepeat, Sx = "F", Template = FRepeat)

TM.MRecover <- sort(pvalues[2, pvalues[2,]<cutoff & pvalues[1,]<cutoff & pvalues[3,]>cutoff])
Cor.fun(TM = TM.MRecover, Sx = "M", Template = MRecover)

TM.FRecover <- sort(pvalues[5, pvalues[5,]<cutoff & pvalues[4,]<cutoff & pvalues[6,]>cutoff])
Cor.fun(TM = TM.FRecover, Sx = "F", Template = FRecover)

TM.MRestraint <- sort(pvalues[3, pvalues[3,]<cutoff & pvalues[1,]<cutoff & pvalues[2,]>cutoff])
Cor.fun(TM = TM.MRestraint, Sx = "M", Template = MRestraint)

TM.FRestraint <- sort(pvalues[6, pvalues[6,]<cutoff & pvalues[4,]<cutoff & pvalues[5,]>cutoff])
Cor.fun(TM = TM.FRestraint, Sx = "F", Template = FRestraint)



#Contrast based on pattern matched to sorted patterns
#Repeat (assumes A=N) and fold change is about R; Recover (assumes N=R) and fold change is about A, and Restraint (assumes A=R) and fold change is about A and R.
##Set up

library(circlize)
library(ComplexHeatmap)
library(tidyverse)
library(dplyr)
library(KEGGREST)
library(gageData)
library(gage)
library(org.Rn.eg.db)
library(ermineR)
# download the latest GO.xml file if it doesn't already exist
if (!file.exists("GO.xml")) { goToday("GO.xml") }
if (!file.exists("Generic_rat")) { download.file("https://gemma.msl.ubc.ca/annots/Generic_rat_noParents.an.txt.gz","Generic_rat") }
data(kegg.sets.rn) # dowload the rat KEGG set
data(sigmet.idx.rn)
kegg.sets.rn = kegg.sets.rn[sigmet.idx.rn] 
Cat.search <- read.csv("Category search.csv")
SSdes <- data.frame(subset(des, select = c("Sex", "Stress")))

FDRcutoff = 0.15 #Set FDR cut off
Patcm<-makeContrasts(levels=Maindm, MRepeat=SSM.R-(SSM.N+SSM.A)/2, MRecover=SSM.A-(SSM.N+SSM.R)/2, MRestraint=(SSM.A+SSM.R)/2-SSM.N, FRepeat=SSF.R-(SSF.N+SSF.A)/2, FRecover=SSF.A-(SSF.N+SSF.R)/2, FRestraint=(SSF.A+SSF.R)/2-SSF.N, FNvMN=SSF.N-SSM.N)
Patf<-lmFit(vdat, Maindm, weights=vdat$weights)
Patf<-contrasts.fit(Patf, Patcm)
Patf<-eBayes(Patf)

#Similar to small function (1a) extract coeffecients of interest, (1b) make p value frequency distribition, (2) subset genes that meet FDR cutoff (3) subset genes that meet template matching/sorting cutoffs, (3a) add data and draw heatmaps (by cluster, by row means, by log FC) (3c) addcategories and save to csv, (3d) run through Kegg database for ontology
#Fill in coef = whatever the coefficient is, coefsx = opposite sex coef, TM = the template match result, Sx = "M" or "F", Str = "N", "A", "R"
TM_statsfun <- function(coef, coefsx, TM, Sx, SxO, Str){
  df.1a <- topTable(Patf, coef = coef, p.value=1, n=nrow(vdat))
  df.1a <- df.1a[order(row.names(df.1a)), ]
  write.csv(df.1a, file = paste("Spreadsheet Pat ", coef, " uncorrected.csv", sep = ""))
  assign(c(paste("Pat.", coef, sep = "")), df.1a, envir = .GlobalEnv) #Save in Global environment
  
  Hist.1b <- hist(topTable(Patf, coef = coef, number = 100000)[,"P.Value"], main = coef, ylab = "Number of genes", xlab = "P value")
  dev.copy(pdf, file = paste("Pval frequency distribution Pat ", coef, ".pdf", sep = ""))
  dev.off()
  dev.copy(jpeg, file = paste("Pval frequency distribution Pat ", coef, ".jpeg", sep = ""))
  dev.off()
  
  df.2 <- subset(df.1a, adj.P.Val<FDRcutoff)
  
  if(nrow(df.2)<1){print("No DEGs")
    df.3a <- data.frame(matrix(NA, nrow=0, ncol=50))
    df.3b <- data.frame(df.3a) %>% rownames_to_column("Gene")
    assign(c(paste("Pat.Sort.", coef, sep = "")), df.3b, envir = .GlobalEnv)
  }else{
    df.3 <- subset(df.2, rownames(df.2) %in% rownames(TM))
    df.3a <- subset(vdatweights, rownames(vdatweights) %in% rownames(df.3))
    df.3b <- data.frame(df.3, df.3a) %>% rownames_to_column("Gene")
    df.3c <- merge(df.3b, Cat.search, by = "Gene", all.x = TRUE) #add KEGG terms to each row
    if(Sx == "M"){df.3c$Sex <- "Male"}else{df.3c$Sex <- "Female"}
    if(Str == "N"){df.3c$Response.Pattern <- "Restraint"}else{if(Str == "A"){df.3c$Response.Pattern <- "Recover"}else{df.3c$Response.Pattern <- "Repeat"}}
    assign(c(paste("Pat.Sort.", coef, sep = "")), df.3c, envir = .GlobalEnv) #Save in Global environment
    write.csv(df.3c, file = paste("Spreadsheet Final", coef, "FDR corrected.csv"))
    
    
    if(nrow(df.3a)<5){print("Few DEGs")}else{
      
      #Heatmaps
      Sc <- t(scale(t(df.3a))) #scale data
      #Getting the means of all repeat samples
      
      
      #cluster heatmap
      htc <- Heatmap(Sc,
                     heatmap_legend_param = list(title = "Legend"), column_title = coef,
                     row_title = "Differentially Expresssed Genes",
                     cluster_rows = TRUE, cluster_columns = FALSE,
                     show_column_names = TRUE, show_row_names = FALSE,
                     col = colorRamp2(c(-4, 0, 4), c("blue","black", "yellow")),
                     top_annotation = HeatmapAnnotation(Sex = SSdes$Sex, Stress = SSdes$Stress, col = list(Sex = c("F" = "deeppink", "M" = "Blue"), Stress = c("N" = "green", "A" = "red","R" = "yellow")))
      ) #Heatmap specifics order rows
      draw(htc)
      
      
      #Arrange by row means
      rowMeans <- data.frame(rowMeans(Sc[,c(colnames(Sc) %in% rownames(des[des$Sex %in% Sx & des$Stress %in% Str,]))])) #Row means match group of interest
      colnames(rowMeans) <- c("Means")
      rowMeans <- rowMeans[order(-rowMeans$Means),, drop = FALSE] #Order row means based on value
      Sc <- Sc[order(match(rownames(Sc), rownames(rowMeans))),] #Order data based on row means
      htg <- Heatmap(Sc,
                     heatmap_legend_param = list(title = "Legend"), column_title = coef,
                     row_title = "Differentially Expresssed Genes",
                     cluster_rows = FALSE, cluster_columns = FALSE,
                     show_column_names = TRUE, show_row_names = FALSE,
                     col = colorRamp2(c(-4, 0, 4), c("blue","black", "yellow")),
                     top_annotation = HeatmapAnnotation(Sex = SSdes$Sex, Stress = SSdes$Stress, col = list(Sex = c("F" = "deeppink", "M" = "Blue"), Stress = c("N" = "green", "A" = "red","R" = "yellow")))
      ) #Heatmap specifics order rows
      draw(htg)
      
      #Log FC heatmap contrasting male and female
      df.sx <- topTable(Patf, coef = coefsx, p.value=1, n=nrow(vdat))
      df.sx <- subset(df.sx, rownames(df.sx) %in% rownames(df.3))
      logFC <- data.frame(df.3$logFC, df.sx$logFC)
      colnames(logFC) <- c("M", "F")
      rownames(logFC) <- rownames(df.3)
      if(Sx == "M"){logFC <- logFC[order(-logFC$M),]
      htl <- Heatmap(logFC$M, heatmap_legend_param = list(title = "Legend"), row_title = "Differentially Expresssed Genes", column_title = "Male", cluster_rows = FALSE, show_column_names = FALSE, col = colorRamp2(c(-2, 0, 2), c("blue","black", "yellow"))) +
        Heatmap(logFC$F, heatmap_legend_param = list(title = "Legend"), row_title = "Differentially Expresssed Genes", column_title = "Female", cluster_rows = FALSE, show_column_names = FALSE, show_heatmap_legend = FALSE, col = colorRamp2(c(-3, 0, 3), c("blue","black", "yellow")))
      }else{
        logFC <- logFC[order(-logFC$F),]
        htl <- Heatmap(logFC$F, heatmap_legend_param = list(title = "Legend"), row_title = "Differentially Expresssed Genes", column_title = "Female", cluster_rows = FALSE, show_column_names = FALSE, col = colorRamp2(c(-2, 0, 2), c("blue","black", "yellow"))) +
          Heatmap(logFC$M, heatmap_legend_param = list(title = "Legend"), row_title = "Differentially Expresssed Genes", column_title = "Male", cluster_rows = FALSE, show_column_names = FALSE, show_heatmap_legend = FALSE, col = colorRamp2(c(-3, 0, 3), c("blue","black", "yellow")))
      }
      
      if(nrow(Sc)>50){
        pdf(file=paste("Heatmap 'relative' ", coef, ".pdf", sep = ""), width=7, height=as.numeric((7/958*70) + (7/958*45) + ((7/958*2)*1*as.numeric(nrow(Sc))))
        )
        draw(htg)
        dev.off()
        
        jpeg(file=paste("Heatmap 'relative' ", coef, ".jpeg", sep = ""), width=480, height=as.numeric(36+26+(1*as.numeric(nrow(Sc))))
        )
        draw(htg)
        dev.off()
      }
      else{
        pdf(file=paste("Heatmap 'relative' ", coef, ".pdf", sep = "")
        )
        draw(htg)
        dev.off()
        
        jpeg(file=paste("Heatmap 'relative' ", coef, ".jpeg", sep = "")
        )
        draw(htg)
        dev.off() 
      }
      pdf(file=paste("Heatmap same-size ", coef, ".pdf", sep = "")
      )
      draw(htg)
      dev.off()
      
      jpeg(file=paste("Heatmap same-size ", coef, ".jpeg", sep = "")
      )
      draw(htg)
      dev.off()
      
      draw(htl)
      pdf(file=paste("Heatmap logFC ", coef, ".pdf", sep = "")
      )
      draw(htl)
      dev.off()
      
      jpeg(file=paste("Heatmap logFC ", coef, ".jpeg", sep = "")
      )
      draw(htl)
      dev.off()
      
      #Kegg
      # Feed KEGG  logFC or p values so it can rank them.
      df.3d <- df.3 %>% rownames_to_column("gene")
      df.3d$abs <- abs(df.3[,1])
      df.3d <- df.3d %>%
        dplyr::select(gene, abs) %>%
        arrange(desc(abs))  %>%
        column_to_rownames("gene") 
      
      #Extract ontological information from KEGG database
      df.3e <- df.3d
      df.3e$entrezid = mapIds(org.Rn.eg.db,
                              keys=row.names(df.3e), 
                              column="ENTREZID",
                              keytype="SYMBOL",
                              multiVals="first")
      df.3e <- df.3e[complete.cases(df.3e),]
      df.3e <- df.3e %>%
        rownames_to_column("gene") %>%
        dplyr::select(entrezid, abs) %>%
        column_to_rownames("entrezid")
      
      KEGG <- gage(df.3e, gsets=kegg.sets.rn, same.dir = TRUE)
      lapply(KEGG, head, n = 30)
      KEGG.Res <- rbind(data.frame(KEGG$greater), data.frame(KEGG$less))
      KEGG.Res <- KEGG.Res[complete.cases(KEGG.Res),]
      if(nrow(KEGG.Res)<1){print("No Pathway")}else{
        write.csv(KEGG.Res, file=paste("Kegg log ", coef, ".csv", sep = ""))
      }
      
      #GO
      #Seperate + and - DEGs based on LOGFC and rank
      df.3f <- df.3 %>% rownames_to_column("gene")
      df.3fup <- subset(df.3f, logFC>0)
      df.3fup <- df.3fup %>%
        dplyr::select(gene, logFC) %>%
        arrange(desc(logFC))  %>%
        column_to_rownames("gene")
      
      df.3fdn <- subset(df.3f, logFC<0)
      df.3fdn <- df.3fdn %>%
        dplyr::select(gene, logFC) %>%
        arrange(logFC)  %>%
        column_to_rownames("gene")  
      
      GO <- precRecall(scores = df.3fup, 
                       scoreColumn = 1, # column 1 is the scores 
                       bigIsBetter = TRUE, # larger logFC should be ranked higher
                       annotation = "Generic_rat", # ask ermineJ to use the Generic_rat annotation file (will automatically download)
                       aspects = "B", # look at only biological processes .......These are aspects from the GO file (database) there is also M for molecular, and C for cellular component.
                       iterations = 10000, # 10K sampling iterations so that results are stable
                       geneSetDescription = "GO.xml") # use the GO XML file in current directory
      
      #Note that the output of ermineJ has two components: 1. results and 2. details.
      GOsum.B <- GO$results %>% 
        dplyr::select(Name, ID, RawScore, Pval, CorrectedPvalue) #ouptut$result is a tibble containing the list of gene sets (in our case, GO terms) analyzed as well as their IDs, scores, among other information.
      GOsum.B$RawScore <- GOsum.B$RawScore*100
      GOsum.B <- add_column(GOsum.B, Process="Biological", .after=0)
      
      GO <- precRecall(scores = df.3fup, scoreColumn = 1, bigIsBetter = TRUE, annotation = "Generic_rat", aspects = "M", iterations = 10000, geneSetDescription = "GO.xml")
      GOsum.M <- GO$results %>% dplyr::select(Name, ID, RawScore, Pval, CorrectedPvalue)
      GOsum.M$RawScore <- GOsum.M$RawScore*100
      GOsum.M <- add_column(GOsum.M, Process="Molecular", .after=0)
      
      GO <- precRecall(scores = df.3fup, scoreColumn = 1, bigIsBetter = TRUE, annotation = "Generic_rat", aspects = "C", iterations = 10000, geneSetDescription = "GO.xml")
      GOsum.C <- GO$results %>% dplyr::select(Name, ID, RawScore, Pval, CorrectedPvalue)
      GOsum.C$RawScore <- GOsum.C$RawScore*100
      GOsum.C <- add_column(GOsum.C, Process="Cellular", .after=0)
      
      GOsum <- rbind(GOsum.B, GOsum.C, GOsum.M) %>% arrange(CorrectedPvalue)
      
      colnames(GOsum) <- c("Process","GO Process", "GO ID", "Enrichment Score", "Enrichment p-value (geometric mean)", "Corrected Enrichment p-value (geometric mean)")
      
      if(nrow(GOsum)<1){print("No GO")}else{
        write.csv(GOsum, file = paste("GO upregulated", coef, ".csv"))}
      
      GO <- precRecall(scores = df.3fdn, 
                       scoreColumn = 1, # column 1 is the scores 
                       bigIsBetter = TRUE, # larger logFC should be ranked higher
                       annotation = "Generic_rat", # ask ermineJ to use the Generic_rat annotation file (will automatically download)
                       aspects = "B", # look at only biological processes .......These are aspects from the GO file (database) there is also M for molecular, and C for cellular component.
                       iterations = 10000, # 10K sampling iterations so that results are stable
                       geneSetDescription = "GO.xml") # use the GO XML file in current directory
      
      #Note that the output of ermineJ has two components: 1. results and 2. details.
      GOsum.B <- GO$results %>% 
        dplyr::select(Name, ID, RawScore, Pval, CorrectedPvalue) #ouptut$result is a tibble containing the list of gene sets (in our case, GO terms) analyzed as well as their IDs, scores, among other information.
      GOsum.B$RawScore <- GOsum.B$RawScore*100
      GOsum.B <- add_column(GOsum.B, Process="Biological", .after=0)
      
      GO <- precRecall(scores = df.3fdn, scoreColumn = 1, bigIsBetter = TRUE, annotation = "Generic_rat", aspects = "M", iterations = 10000, geneSetDescription = "GO.xml")
      GOsum.M <- GO$results %>% dplyr::select(Name, ID, RawScore, Pval, CorrectedPvalue)
      GOsum.M$RawScore <- GOsum.M$RawScore*100
      GOsum.M <- add_column(GOsum.M, Process="Molecular", .after=0)
      
      GO <- precRecall(scores = df.3fdn, scoreColumn = 1, bigIsBetter = TRUE, annotation = "Generic_rat", aspects = "C", iterations = 10000, geneSetDescription = "GO.xml")
      GOsum.C <- GO$results %>% dplyr::select(Name, ID, RawScore, Pval, CorrectedPvalue)
      GOsum.C$RawScore <- GOsum.C$RawScore*100
      GOsum.C <- add_column(GOsum.C, Process="Cellular", .after=0)
      
      GOsum <- rbind(GOsum.B, GOsum.C, GOsum.M) %>% arrange(CorrectedPvalue)
      
      colnames(GOsum) <- c("Process","GO Process", "GO ID", "Enrichment Score", "Enrichment p-value (geometric mean)", "Corrected Enrichment p-value (geometric mean)")
      
      if(nrow(GOsum)<1){print("No GO")}else{
        write.csv(GOsum, file = paste("GO downregulated", coef, ".csv"))}
      
    } #close if No DEGs
  } #close if Few DEGs
} #close fun

TM_statsfun(coef = "MRepeat", coefsx = "FRepeat", TM = TM.MRepeat, Sx = "M", Str = "R")
TM_statsfun(coef = "MRecover", coefsx = "FRecover", TM.MRecover, Sx = "M", Str = "A")
TM_statsfun(coef = "MRestraint", coefsx = "FRestraint", TM.MRestraint, Sx = "M", Str = "N")
TM_statsfun(coef = "FRepeat", coefsx = "MRepeat", TM = TM.FRepeat, Sx = "F", Str = "R")
TM_statsfun(coef = "FRecover", coefsx = "MRecover", TM.FRecover, Sx = "F", Str = "A")
TM_statsfun(coef = "FRestraint", coefsx = "MRestraint", TM.FRestraint, Sx = "F", Str = "N")

Cat.All <- rbind(Pat.Sort.MRecover, Pat.Sort.MRepeat, Pat.Sort.MRestraint, Pat.Sort.FRecover, Pat.Sort.FRepeat, Pat.Sort.FRestraint)
write.csv(Cat.All, "Sup 1 Raphe.csv")


#P.Value Scatterplots
#logcutoff (absolute log 10 of the FDR) is set the same as the FDR cutoff
library(ggpmisc)
library(tidyverse)
library(dplyr)
#log cut off
logcutoff = abs(log10(0.135)) #This is not accurate and is for illustrative purpose only

#pvalue scatterplot function requires the toptable dfs for both male and female and a filename.
Scat.fun <- function(PatM, PatF, filename){
  #Sorting and log transforming
  pval <- data.frame(PatM$adj.P.Val, PatF$adj.P.Val)
  pval <- log10(pval)
  pval <- abs(pval)
  colnames(pval) <- c("Mp","Fp")
  
  #Determining which are significant in both or either
  pval <- mutate(pval, MandF = ifelse(pval$Mp >= logcutoff & pval$Fp >= logcutoff, 1, 0))
  pval <- mutate(pval, MorF = ifelse(pval$Mp > logcutoff |  pval$Fp > logcutoff, 1, 0))
  pval <- mutate(pval, Sums = rowSums(pval[, c(3,4)]))
  
  #plot
  scat <- ggplot(pval, aes(x = Mp, y = Fp)) +
    xlim(0,2) + ylim(0,2) +
    geom_point(aes(colour = cut(Sums, c(-Inf, 0, 1, 1.9, Inf))), show.legend = FALSE, size = 1, shape = 15) +
    scale_colour_manual(name = "Sums",
                        values = c("(-Inf,0]" = "black",
                                   "(0,1]" = "darkred",
                                   "(1.9, Inf]" = "red")) +
    labs(x = "Male log P Value", y = "Female log P Value", title = filename) +
    theme(text = element_text(size=20), plot.title = element_text(hjust = .5)) +
    coord_fixed(ratio = 1) +
    stat_poly_eq(parse=TRUE, aes(label = ..rr.label..), formula=x~y, label.x = 1.5) +
    theme(panel.background = element_blank(), axis.line = element_blank()) 
  ggsave(paste("P Value scatterplot", filename, ".jpeg"), plot = scat)
  print(scat)
  
  #plot for use in illustrator
  ggplot(pval, aes(x = Mp, y = Fp)) +
    xlim(0,2) + ylim(0,2) +
    geom_point(aes(colour = cut(Sums, c(-Inf, 0, 1, 1.9, Inf))), show.legend = FALSE, size = 2, shape = 15) +
    scale_colour_manual(name = "Sums",
                        values = c("(-Inf,0]" = "black",
                                   "(0,1]" = "darkred",
                                   "(1.9, Inf]" = "red")) +
    coord_fixed(ratio = 1) +
    theme_void() 
  ggsave(paste("P Value scatterplot", filename, ".pdf"), plot = scat)
}

Scat.fun(PatM = Pat.MRepeat, PatF = Pat.FRepeat, filename = "Repeat")
Scat.fun(PatM = Pat.MRecover, PatF = Pat.FRecover, filename = "Recover")
Scat.fun(PatM = Pat.MRestraint, PatF = Pat.FRestraint, filename = "Restraint")


#Venns
##Male stress responses

library(tidyverse)
library(dplyr)

C1 <- merge(merge(Pat.Sort.MRecover, Pat.Sort.MRepeat, by = "Gene", all = T), Pat.Sort.MRestraint, by = "Gene", all = T)
C1[is.na(C1)] <- 0
C2 <- vennCounts(cbind(C1$adj.P.Val.x>0, C1$adj.P.Val.y>0, C1$adj.P.Val))
vennDiagram(C2, names = c("Recover", "Repeat", "Restraint"), circle.col = c("green", "yellow", "red"), main="Male")
dev.copy(jpeg, 'Venn Male.jpeg')
dev.off()


##Female stress responses

C1 <- merge(merge(Pat.Sort.FRecover, Pat.Sort.FRepeat, by = "Gene", all = T), Pat.Sort.FRestraint, by = "Gene", all = T)
C1[is.na(C1)] <- 0
C2 <- vennCounts(cbind(C1$P.Value.x>0, C1$P.Value.y>0, C1$P.Value))
vennDiagram(C2, names = c("Recover", "Repeat", "Restraint"), circle.col = c("green", "yellow", "red"), main="Female")
dev.copy(jpeg, 'Venn Female.jpeg')
dev.off()


##Repeat MvF

C1 <- merge(Pat.Sort.MRepeat, Pat.Sort.FRepeat, by = "Gene", all = T)
C1[is.na(C1)] <- 0
C2 <- vennCounts(cbind(C1$P.Value.x>0, C1$P.Value.y>0, C1$P.Value))
vennDiagram(C2, names = c("Male", "Female"), circle.col = c("blue", "magenta"), main="Repeat")
dev.copy(jpeg, 'Venn Repeat.jpeg')
dev.off()


##Recover MvF

C1 <- merge(Pat.Sort.MRecover, Pat.Sort.FRecover, by = "Gene", all = T)
C1[is.na(C1)] <- 0
C2 <- vennCounts(cbind(C1$P.Value.x>0, C1$P.Value.y>0, C1$P.Value))
vennDiagram(C2, names = c("Male", "Female"), circle.col = c("blue", "magenta"), main="Recover")
dev.copy(jpeg, 'Venn Recover.jpeg')
dev.off()


##Restraint MvF

C1 <- merge(Pat.Sort.MRestraint, Pat.Sort.FRestraint, by = "Gene", all = T)
C1[is.na(C1)] <- 0
C2 <- vennCounts(cbind(C1$P.Value.x>0, C1$P.Value.y>0, C1$P.Value))
vennDiagram(C2, names = c("Male", "Female"), circle.col = c("blue", "magenta"), main="Restraint")
dev.copy(jpeg, 'Venn Restraint.jpeg')
dev.off()


###ERMINE R

library(ermineR)
# download the latest GO.xml file if it doesn't already exist
if (!file.exists("GO.xml")) { goToday("GO.xml") }


Erminefun <- function(genelist, name){
  # You can feed it logFC or p values ermineR needs to rank them.
  logFCabs <- genelist %>%
    mutate(abs = abs(logFC)) %>%
    dplyr::select(Gene, abs) %>%
    arrange(desc(abs)) %>%
    column_to_rownames("Gene")
  
  GO <- precRecall(scores = logFCabs, 
                   scoreColumn = 1, # column 1 is the scores 
                   bigIsBetter = TRUE, # larger logFC should be ranked higher
                   annotation = "Generic_rat", # ask ermineJ to use the Generic_rat annotation file (will automatically download)
                   aspects = "B", # look at only biological processes .......These are aspects from the GO file (database) there is also M for molecular, and C for cellular component.
                   iterations = 10000, # 10K sampling iterations so that results are stable
                   geneSetDescription = "GO.xml") # use the GO XML file in current directory
  
  #Note that the output of ermineJ has two components: 1. results and 2. details.
  GOsum.B <- GO$results %>% 
    dplyr::select(Name, ID, RawScore, Pval, CorrectedPvalue) #ouptut$result is a tibble containing the list of gene sets (in our case, GO terms) analyzed as well as their IDs, scores, among other information.
  GOsum.B$RawScore <- GOsum.B$RawScore*100
  GOsum.B <- add_column(GOsum.B, Process="Biological", .after=0)
  
  GO <- precRecall(scores = logFCabs, scoreColumn = 1, bigIsBetter = TRUE, annotation = "Generic_rat", aspects = "M", iterations = 10000, geneSetDescription = "GO.xml")
  GOsum.M <- GO$results %>% dplyr::select(Name, ID, RawScore, Pval, CorrectedPvalue)
  GOsum.M$RawScore <- GOsum.M$RawScore*100
  GOsum.M <- add_column(GOsum.M, Process="Molecular", .after=0)
  
  GO <- precRecall(scores = logFCabs, scoreColumn = 1, bigIsBetter = TRUE, annotation = "Generic_rat", aspects = "C", iterations = 10000, geneSetDescription = "GO.xml")
  GOsum.C <- GO$results %>% dplyr::select(Name, ID, RawScore, Pval, CorrectedPvalue)
  GOsum.C$RawScore <- GOsum.C$RawScore*100
  GOsum.C <- add_column(GOsum.C, Process="Cellular", .after=0)
  
  GOsum <- rbind(GOsum.B, GOsum.C, GOsum.M) %>% arrange(CorrectedPvalue)
  
  colnames(GOsum) <- c("Process","GO Process", "GO ID", "Enrichment Score", "Enrichment p-value (geometric mean)", "Corrected Enrichment p-value (geometric mean)")
  head(GOsum)
  write.csv(GOsum, file = paste("GO", name, ".csv"))
}

Male <- rbind(Pat.Sort.MRecover, Pat.Sort.MRepeat, Pat.Sort.MRestraint)
Erminefun(Male, "Male")

Female <- rbind(Pat.Sort.FRecover, Pat.Sort.FRepeat, Pat.Sort.FRestraint)
Erminefun(Female, "Female")


#Citations

citation("limma")
citation("ggplot2")
citation("tidyverse")
citation("ComplexHeatmap")
citation("reshape2")
citation("ermineR")
citation("KEGGREST")
citation("gageData")
citation("ermineR")





